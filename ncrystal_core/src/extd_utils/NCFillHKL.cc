////////////////////////////////////////////////////////////////////////////////
//                                                                            //
//  This file is part of NCrystal (see https://mctools.github.io/ncrystal/)   //
//                                                                            //
//  Copyright 2015-2026 NCrystal developers                                   //
//                                                                            //
//  Licensed under the Apache License, Version 2.0 (the "License");           //
//  you may not use this file except in compliance with the License.          //
//  You may obtain a copy of the License at                                   //
//                                                                            //
//      http://www.apache.org/licenses/LICENSE-2.0                            //
//                                                                            //
//  Unless required by applicable law or agreed to in writing, software       //
//  distributed under the License is distributed on an "AS IS" BASIS,         //
//  WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.  //
//  See the License for the specific language governing permissions and       //
//  limitations under the License.                                            //
//                                                                            //
////////////////////////////////////////////////////////////////////////////////

#include "NCrystal/internal/extd_utils/NCFillHKL.hh"
#include "NCrystal/internal/extd_utils/NCElasCfg.hh"
#include "NCFillHKL_FMA.hh"
#include "NCrystal/internal/extd_utils/NCOrientUtils.hh"
#include "NCrystal/internal/utils/NCRotMatrix.hh"
#include "NCrystal/internal/utils/NCLatticeUtils.hh"
#include "NCrystal/internal/utils/NCString.hh"
#include "NCrystal/internal/phys_utils/NCEqRefl.hh"
#include "NCrystal/internal/extd_utils/NCInfoUtils.hh"
#include "NCrystal/internal/phys_utils/NCUijUtils.hh"
#include "NCrystal/internal/sgsym/NCSGSymmetry.hh"
#include "NCrystal/internal/utils/NCMsg.hh"
#include "NCrystal/internal/utils/NCGaussLegendre.hh"

namespace NC = NCrystal;

namespace NCRYSTAL_NAMESPACE {
  namespace {
    using SmallVectD = SmallVector<double,64>;//64 atomic positions is usually (but not always) enough.

    inline void fillHKL_getWhkl(SmallVectD& out_whkl, const double ksq, const SmallVectD & msd)
    {
      nc_assert( msd.size() == out_whkl.size() );
      //Sears, Acta Cryst. (1997). A53, 35-45
      double kk2 = 0.5*ksq;

      //NB: Do not call out_whkl.clear() followed by push_back, as the usage of
      //SmallVector means we will discard the large allocation and have to do
      //constant reallocations!!

      auto it = msd.begin();
      auto itE = msd.end();
      auto itOut = out_whkl.begin();
      for( ; it!=itE; ++it )
        *itOut++ = kk2*(*it);
    }
  }
}

namespace NCRYSTAL_NAMESPACE {
  //|k|^2 by the FMA-dispatched kernel (a friend of KSqCalc):
  ncforceinline
  double detail_ksqFillHKLKernel( const KSqCalc& c, int h, int k, int l )
  {
    return NCRYSTAL_APPLY_C_NAMESPACE(detail_fillhkl_ksq)(
      c.m_factor, c.m_group_of_term, c.m_ngroups, h, k, l );
  }
}

namespace NCRYSTAL_NAMESPACE {
  namespace {
    constexpr const double fsquarecut_lowest_possible_value = 1.0e-300;

    //While filling, planes with |F|^2 below this value times sum(b^2) over
    //the unit cell (the typical |F|^2 at low q) are always skipped. This
    //removes impossible reflections, and bounds the memory used before the
    //final cut, at a negligible cost of its budget:
    constexpr double fsquared_precut = 1e-8;

    //Contributions mult*d*|F|^2 of the planes, binned in |F|^2 by binary
    //exponent and mantissa (exact, so the bins and thus the final |F|^2 cut
    //are identical on all platforms), with 4 bins per factor of 2:
    class FSqCutHistogram final {
    public:
      void add( double fsq, double contrib )
      {
        nc_assert( fsq > 0.0 && contrib >= 0.0 );
        int e;
        const double m = std::frexp( fsq, &e );//m in [0.5,1)
        const int j = ( m < kEdges[1] ? 0
                        : ( m < kEdges[2] ? 1 : ( m < kEdges[3] ? 2 : 3 ) ) );
        const std::size_t ibin = static_cast<std::size_t>( 4 * ( e - kEMin )
                                                           + j );
        nc_assert_always( e >= kEMin && ibin < m_bins.size() );
        m_bins[ibin] += contrib;
        m_total += contrib;
      }

      double total() const { return m_total; }

      //Largest bin edge t for which the planes with |F|^2<t contribute at
      //most maxcontrib in total (the edge of the lowest non-empty bin, which
      //cuts nothing, if not even that bin fits):
      double threshold( double maxcontrib ) const
      {
        double cum = 0.0;
        for ( auto i : ncrange( m_bins.size() ) ) {
          if ( !m_bins[i] )
            continue;
          if ( cum + m_bins[i] > maxcontrib )
            return lowerEdge( i );
          cum += m_bins[i];
        }
        return kInfinity;
      }

    private:
      //Mantissa edges 2^(-1+j/4) (rounded, which keeps the bins exact):
      static constexpr double kEdges[4] = { 0.5, 0.5946035575013605,
                                            0.7071067811865476,
                                            0.8408964152537145 };
      static constexpr int kEMin = -1100;//below the smallest denormal
      static constexpr int kEMax = 1100;
      std::vector<double> m_bins = std::vector<double>( 4 * ( kEMax - kEMin ),
                                                        0.0 );
      double m_total = 0.0;
      static double lowerEdge( std::size_t ibin )
      {
        const int e = static_cast<int>( ibin / 4 ) + kEMin;
        return std::ldexp( kEdges[ibin % 4], e );
      }
    };

    //The |F|^2 threshold for the final cut, given the histogram of the
    //planes kept while filling. The planes skipped by the pre-cut contribute
    //at most precut*sum(d) over all hkl points in the d-spacing range, i.e.
    //precut*2pi*V*(kmax^2-kmin^2) with k=1/d (V points per unit k-volume):
    double finalFSquaredCut( const FSqCutHistogram& hist,
                             const StructureInfo& si, const FillHKLCfg& cfg,
                             double precut )
    {
      if ( !( cfg.fsqcut_fraction > 0.0 ) )
        return 0.0;
      const double kmin = 1.0 / cfg.dcutoffup;
      const double kmax = 1.0 / cfg.dcutoff;
      const double precut_contrib = ( precut * k2Pi * si.volume
                                      * ( kmax * kmax - kmin * kmin ) );
      const double budget = cfg.fsqcut_fraction * hist.total() - precut_contrib;
      return budget > 0.0 ? hist.threshold( budget ) : 0.0;
    }

    //Memory per family kept by the list (HKLInfo) and by the powder Bragg
    //model (two doubles per distinct d-spacing). Fixed values (those of 64
    //bit platforms) are used, so limits and estimates are the same
    //everywhere:
    constexpr double bytes_per_family = 48.0;

    //Without space group, the memory used while filling, per family (HKLInfo,
    //sums of deviations, and an index entry counted thrice for its growth and
    //merging) and per member (family index and HKL), which exceeds that of the
    //final list:
    constexpr double bytes_per_family_nosymfill = 32.0 + 16.0 + 3 * 16.0;
    constexpr double bytes_per_member_nosymfill = 16.0;

    //Elements appended at the back and consumed from the front, stored in
    //fixed-size chunks which are freed once consumed (unlike std::deque, the
    //memory used is the same on all platforms):
    template<class T>
    class ChunkedQueue final : private MoveOnly {
    public:
      ChunkedQueue() = default;
      explicit ChunkedQueue( std::size_t n )
      {
        while ( m_end < n ) {
          m_chunks.push_back( ncmake_unique_array<T>( kChunk ) );
          m_end = ncmin( n, m_end + kChunk );
        }
      }
      std::size_t size() const noexcept { return m_end - m_begin; }
      bool empty() const noexcept { return m_end == m_begin; }
      T& operator[]( std::size_t i )
      {
        nc_assert( i < size() );
        const std::size_t j = m_begin + i;
        return m_chunks[j / kChunk][j % kChunk];
      }
      T& front() { return (*this)[0]; }
      T& back() { return (*this)[size()-1]; }
      void push_back( const T& t )
      {
        if ( m_end % kChunk == 0 )
          m_chunks.push_back( ncmake_unique_array<T>( kChunk ) );
        m_chunks[m_end / kChunk][m_end % kChunk] = t;
        ++m_end;
      }
      void pop_front()
      {
        nc_assert( !empty() );
        if ( ++m_begin % kChunk == 0 || m_begin == m_end )
          m_chunks[(m_begin - 1) / kChunk].reset();
      }
      void clear()
      {
        m_chunks.clear();
        m_begin = m_end = 0;
      }
    private:
      static constexpr std::size_t kChunk = 8192;
      SmallVector<std::unique_ptr<T[]>,1> m_chunks;
      std::size_t m_begin = 0;
      std::size_t m_end = 0;
    };

    [[noreturn]] void throwTooMuchMemory( const FillHKLCfg& cfg )
    {
      NCRYSTAL_THROW2(CalcError,"The list of HKL planes would need more than"
                      " the allowed "<<fmt(cfg.max_bytes*1e-6)<<" MB of"
                      " memory to reach dcutoff = "<<fmt(cfg.dcutoff)
                      <<" Aa (try a larger dcutoff value or, if applicable, a"
                      " higher elaslux value).");
    }

    //For validation plots, a single plane can be selected via the env var
    //FILLHKL_SELECTHKL="h,k,l". The normal code paths are then used, but with
    //the hkl loop range reduced to what is needed, and the resulting list
    //reduced to the single plane (h,k,l) (and thus implicitly (-h,-k,-l)).
    Optional<HKL> selectedHKLFromEnv()
    {
      Optional<HKL> res;
      std::string selecthklcfg = ncgetenv("FILLHKL_SELECTHKL");
      if ( !selecthklcfg.empty() ) {
        VectS parts;
        split(parts,selecthklcfg,0,',');
        std::int32_t v[3];
        bool ok = parts.size() == 3;
        for ( auto i : ncrange( 3 ) )
          ok = ok && safe_str2int( parts.at(i), v[i] );
        if ( !ok || ( v[0] == 0 && v[1] == 0 && v[2] == 0 ) )
          NCRYSTAL_THROW2(BadInput,"Invalid value of environment variable "
                          <<ncgetenv_varname("FILLHKL_SELECTHKL")<<" (expected"
                          " three integers \"h,k,l\" not all zero, but got \""
                          <<selecthklcfg<<"\").");
        res = HKL( v[0], v[1], v[2] );
      }
      return res;
    }

    //Reduce the loop range, so it still includes sel or -sel:
    template<class TPreCalc>
    void reduceLoopRangeForSelection( TPreCalc& pc, const HKL& sel )
    {
      pc.max_h = std::min( pc.max_h, std::abs( sel.h ) );
      pc.max_k = std::min( pc.max_k, std::abs( sel.k ) );
      pc.max_l = std::min( pc.max_l, std::abs( sel.l ) );
    }

    //Reduce hkllist to a single entry for the selected plane, taking values
    //from the family i for which isInFamily(i) returns true. If the plane is
    //not found, the result is empty if its d-spacing is outside the requested
    //range (e.g. for partial calculations), otherwise an error:
    template<class TFct>
    HKLList reduceToSelected( const HKLList& hkllist, const HKL& sel,
                              bool sel_in_drange, TFct isInFamily )
    {
      HKLList res( HKLInfoType::ExplicitHKLs );
      for ( auto i : ncrange( hkllist.size() ) ) {
        if ( !isInFamily( i ) )
          continue;
        HKLInfo hi;
        hi.dspacing = hkllist[i].dspacing;
        hi.fsquared = hkllist[i].fsquared;
        hi.multiplicity = 2;
        hi.hkl = sel;
        res.push_back( hi, &sel );
        return res;
      }
      if ( !sel_in_drange )
        return res;
      NCRYSTAL_THROW2(CalcError,"The plane ("<<sel.h<<","<<sel.k<<","<<sel.l
                      <<") selected via the environment variable "
                      <<ncgetenv_varname("FILLHKL_SELECTHKL")<<" is not present"
                      " (|F|^2 is below the cut, e.g. due to systematic"
                      " absence).");
    }

    //Whether the plane has d-spacing in the requested range (calculated like
    //in the hkl loops):
    bool isInDRange( const KSqCalc& rec_lat, const PairDD& dcut_interval,
                     const HKL& hkl )
    {
      const double ksq = detail_ksqFillHKLKernel( rec_lat,
                                                  hkl.h, hkl.k, hkl.l );
      return valueInInterval( dcut_interval, k2Pi / std::sqrt( ksq ) );
    }

    struct PreCalc {
      SmallVector<SmallVector<Vector,32>,4> atomic_pos;//atomic coordinates
      SmallVectD csl;//coherent scattering length
      SmallVectD msd;//mean squared displacement
      //Anisotropic displacements (Ustar) at each position, for
      //species with uij (otherwise empty):
      SmallVector<std::vector<UijUtils::Uij>,4> ufrac;
      int max_h, max_k, max_l;
      PairDD ksq_preselect_interval;
      PairDD dcut_interval;
      double fsquarecut;//absolute pre-cut (barn)
    };

    //Anisotropic displacements (Ustar) at the unit cell positions
    //of an AtomInfo, transformed from those of the sites (empty if the
    //sites have no uij):
    std::vector<UijUtils::Uij> positionTensors( const StructureInfo& si,
                                                const AtomInfo& ai )
    {
      std::vector<UijUtils::Uij> res;
      const auto& sites = ai.sites();
      if ( sites.empty() || !sites.front().uij.has_value() )
        return res;
      const SGSymmetry& sym
        = SGSymmetry::get( InfoUtils::getSpaceGroupFromStructureInfo( si ) );
      const auto metric = UijUtils::cellMetric( si.lattice_a, si.lattice_b,
                                                si.lattice_c, si.alpha,
                                                si.beta, si.gamma );
      auto same = []( const Vector& a, const AtomInfo::Pos& b )
      {
        for ( auto k : ncrange( 3 ) ) {
          const double d = a[k] - b[k];
          if ( ncabs( d - std::round( d ) ) > 1e-4 )
            return false;
        }
        return true;
      };
      for ( auto& p : ai.unitCellPositions() ) {
        Optional<UijUtils::Uij> u;
        for ( auto& site : sites ) {
          nc_assert_always( site.uij.has_value() );
          for ( auto& op : sym.operations() ) {
            if ( same( op.apply( site.position.as<Vector>() ), p ) ) {
              u = UijUtils::applySymOpToUstar(
                op, UijUtils::convertUstdToUstar( site.uij.value(), metric ) );
              break;
            }
          }
          if ( u.has_value() )
            break;
        }
        nc_assert_always( u.has_value() );
        res.push_back( u.value() );
      }
      return res;
    }

    PreCalc fillHKLPreCalc( const StructureInfo& si,
                            const AtomInfoList& atomList,
                            const FillHKLCfg& cfg)
    {
      PreCalc res;
      for ( auto& ai : atomList ) {
        nc_assert( ai.msd().has_value() );
        if ( ! ( ncabs( ai.atomData().coherentScatLen() ) > 0.0 ) )
          continue;//ignore "sterile" species
        res.msd.push_back( ai.msd().value() );
        //Average scattering length of the positions (random vacancies):
        res.csl.push_back( ai.atomData().coherentScatLen() * ai.occupancy() );
        SmallVector<Vector,32> pos;
        pos.reserve_hint( ai.unitCellPositions().size() );
        for ( const auto& p : ai.unitCellPositions() )
          pos.push_back( p.as<Vector>() );
        res.atomic_pos.push_back( std::move(pos) );
        res.ufrac.push_back( positionTensors( si, ai ) );
      }

      {
        auto max_hkl = estimateHKLRange( cfg.dcutoff, si.lattice_a,
                                         si.lattice_b, si.lattice_c );
        res.max_h = max_hkl.h;
        res.max_k = max_hkl.k;
        res.max_l = max_hkl.l;
      }

      nc_assert_always(res.msd.size()==res.atomic_pos.size());
      nc_assert_always(res.msd.size()==res.csl.size());

      //Absolute fsquared pre-cut, relative to sum(b^2) over the cell:
      {
        double sumb2 = 0.0;
        for ( auto i : ncrange( res.csl.size() ) )
          sumb2 += ( static_cast<double>( res.atomic_pos[i].size() )
                     * ncsquare( res.csl[i] ) );
        res.fsquarecut = ncmax( cfg.fsqcut_fraction > 0.0
                                ? fsquared_precut * sumb2 : 0.0,
                                fsquarecut_lowest_possible_value );
      }

      auto clampNormal = [](double x)
      {
        //valueInInterval might trigger FPE if used with infinity
        return ncclamp( x, std::numeric_limits<double>::min(), std::numeric_limits<double>::max() );
      };

      //Acceptable range of ksq=(2pi/dspacing)^2 and dspacing (ksq range expanded
      //slightly to avoid removing too much - the real check is on dspacing and is
      //performed later):
      res.ksq_preselect_interval = { clampNormal( (k4PiSq*(1.0-1e-14)) / ncsquare(cfg.dcutoffup) ),
                                     clampNormal( (k4PiSq*(1.0+1e-14)) / ncsquare(cfg.dcutoff) ) };
      res.dcut_interval = { clampNormal(cfg.dcutoff), clampNormal(cfg.dcutoffup) };
      return res;
    }

    class FSquaredCalc {
      //Calculates |F|^2 for HKL points. First call setKSq with the squared
      //length of the wave vector (i.e. the d-spacing) of the HKL point(s),
      //which updates the Debye-Waller factors, and then call calc(..) for any
      //number of HKL points with that ksq value (e.g. symmetry-equivalent
      //ones).
    public:
      //FIXME: I think it is time to remove forceunitdebyewallerfactor again
      FSquaredCalc( const PreCalc& pc, double fsquarecut,
                    bool no_forceunitdebyewallerfactor )
        : m_pc(pc),
          m_fsquarecut(fsquarecut),
          m_use_dw(no_forceunitdebyewallerfactor)
      {
        //init with unit factors in case of forceunitdebyewallerfactor:
        m_whkl.resize(m_pc.msd.size(),1.0);
        //Prepare the arrays for detail_fillhkl_fsq: entries with one factor
        //each, which are one per species, except for species with
        //anisotropic displacements which get one per position (their factors
        //depend on hkl). The coordinates of the positions of all entries are
        //kept in one array, with the factors exp(2pi*i*z) of a step along l:
        auto addPos = [this]( const Vector& p )
        {
          m_xyz.push_back( p.x() );
          m_xyz.push_back( p.y() );
          m_xyz.push_back( p.z() );
          const auto spcp = sincos_2pix( p.z() );
          m_stepc.push_back( spcp.cos );
          m_steps.push_back( spcp.sin );
        };
        for ( auto i : ncrange( m_pc.atomic_pos.size() ) ) {
          auto& pv = m_pc.atomic_pos[i];
          auto& uf = m_pc.ufrac[i];
          if ( uf.empty() ) {
            for ( auto& p : pv )
              addPos( p );
            m_npos.push_back( pv.size() );
            m_species.push_back( static_cast<unsigned>( i ) );
            m_uptrs.push_back( nullptr );
            continue;
          }
          nc_assert_always( uf.size() == pv.size() );
          for ( auto j : ncrange( pv.size() ) ) {
            addPos( pv[j] );
            m_npos.push_back( 1 );
            m_species.push_back( static_cast<unsigned>( i ) );
            m_uptrs.push_back( &uf[j] );
            m_anyaniso = true;
          }
        }
        m_cache_factors.resize(m_npos.size(),0.0);
        m_phre.resize(m_stepc.size(),0.0);
        m_phim.resize(m_stepc.size(),0.0);
      }

      bool empty() const { return m_whkl.empty(); }//all elements have bcoh=0?

      //Returns false if |F|^2 is guaranteed to be below fsquarecut:
      bool setKSq( double ksq )
      {
        if (m_use_dw) nclikely {
          fillHKL_getWhkl(m_whkl, ksq, m_pc.msd);
        }
        //NB: All species are always included (skipping heavily damped ones
        //would bias |F|^2 at first order, for no measurable speedup).
        double real_or_imag_upper_limit(0.0);
        for( unsigned i=0; i < m_npos.size(); ++i ) {
          const double csl = m_pc.csl[m_species[i]];
          if ( m_uptrs[i] ) {
            //Factor set in calc(..), bounded by |csl|:
            real_or_imag_upper_limit += ncabs( csl );
            continue;
          }
          //stable_exp rather than std::exp to avoid libm platform issues:
          double factor = csl*stable_exp(-m_whkl[m_species[i]]);
          m_cache_factors[i] = factor;
          //Assuming cos(phase)*factor=sin(phase)*factor=|factor| gives us a
          //cheap upper limit on fsquared:
          real_or_imag_upper_limit
            = ncfma( double( m_npos[i] ), ncabs( factor ),
                     real_or_imag_upper_limit );
        }
        //If the upper limit on fsq is below fsquarecut, we can skip already and
        //avoid needless calculations further down:
        return !(real_or_imag_upper_limit*real_or_imag_upper_limit*2.0<m_fsquarecut);
      }

      //|F|^2 at (h,k,l). Successive calls along l with the same h and k (as
      //in loops over hkl points) are much faster than others:
      double calc( int h, int k, int l )
      {
        //Debye-Waller factors exp(-2pi^2 h^T Ustar h) of positions with
        //anisotropic displacements:
        if ( m_anyaniso ) {
          const double dh = h, dk = k, dl = l;
          for( unsigned i=0; i < m_npos.size(); ++i ) {
            const UijUtils::Uij* u = m_uptrs[i];
            if ( !u )
              continue;
            const auto& U = *u;
            const double w
              = ( m_use_dw
                  ? 2.0 * kPiSq * ( U[0]*dh*dh + U[1]*dk*dk + U[2]*dl*dl
                                    + 2.0 * ( U[3]*dh*dk + U[4]*dh*dl
                                              + U[5]*dk*dl ) )
                  : 1.0 );
            m_cache_factors[i] = m_pc.csl[m_species[i]] * stable_exp( -w );
          }
        }
        //The actual phase calculations, continuing the row along l of the
        //previous call if possible:
        const bool restart = !( m_rowvalid && h == m_rowh && k == m_rowk
                                && l >= m_rowl );
        const unsigned nsteps = restart ? 0 : static_cast<unsigned>( l - m_rowl );
        m_rowvalid = true;
        m_rowh = h;
        m_rowk = k;
        m_rowl = l;
        return NCRYSTAL_APPLY_C_NAMESPACE(detail_fillhkl_fsq)(
          &m_phre[0], &m_phim[0], &m_xyz[0], &m_stepc[0], &m_steps[0],
          &m_cache_factors[0], &m_npos[0], m_npos.size(), h, k, l, nsteps,
          restart ? 1 : 0 );
      }

      //Upper limit on |F|^2 (all contributions in phase, no Debye-Waller
      //factors):
      double fsquaredUpperLimit() const
      {
        double f = 0.0;
        for ( auto i : ncrange( m_pc.csl.size() ) )
          f += ncabs( m_pc.csl[i] ) * m_pc.atomic_pos[i].size();
        return ncsquare( f );
      }

    private:
      const PreCalc& m_pc;
      double m_fsquarecut;
      bool m_use_dw;
      SmallVectD m_cache_factors;
      SmallVectD m_whkl;
      VectD m_xyz, m_stepc, m_steps, m_phre, m_phim;
      SmallVector<std::size_t,4> m_npos;
      SmallVector<unsigned,4> m_species;
      SmallVector<const UijUtils::Uij*,4> m_uptrs;
      bool m_anyaniso = false;
      bool m_rowvalid = false;
      int m_rowh = 0, m_rowk = 0, m_rowl = 0;
    };

    //Estimated number of hkl points (in the half-space) with dspacing in
    //[dcutoff,dcutoffup]: The reciprocal lattice has a density of V points
    //per Aa^-3 (d*=1/d convention), so this is V times half the volume of the
    //spherical shell with radii 1/dcutoffup and 1/dcutoff:
    double estimateNHKLPoints( const StructureInfo& si, const FillHKLCfg& cfg )
    {
      const double kmin = 1.0 / cfg.dcutoffup;
      const double kmax = 1.0 / cfg.dcutoff;
      return ( 2.0 * kPi / 3.0 ) * si.volume * ( kmax*kmax*kmax
                                                   - kmin*kmin*kmin );
    }

    HKLList calculateHKLPlanesNoSym( const StructureInfo& structureInfo,
                                     const AtomInfoList& atomList,
                                     const FillHKLCfg& cfg,
                                     bool no_forceunitdebyewallerfactor,
                                     bool env_ignorefsqcut,
                                     const Optional<HKL>& selected_hkl )
    {
      //Without space group, planes are grouped into families by (FSquared,
      //dspacing) values. Accepted hkl points are buffered, and whenever the
      //buffer is full (and at the end) sorted by dspacing and merged into the
      //families in a single sweep. The grouping thus does not depend on the
      //loop order or any binning of values, and the memory used for buffering
      //is bounded (in practice a single buffer suffices for most crystals):
      const KSqCalc rec_lat = getKSqCalc( structureInfo );
      auto precalc = fillHKLPreCalc( structureInfo, atomList, cfg );
      if ( selected_hkl.has_value() )
        reduceLoopRangeForSelection( precalc, selected_hkl.value() );
      FSquaredCalc fsqcalc( precalc, precalc.fsquarecut,
                            no_forceunitdebyewallerfactor );

      if ( fsqcalc.empty() )
        return HKLList( HKLInfoType::ExplicitHKLs );//all elements have bcoh=0?

      //Families and their members (as (family index, hkl)) while merging. In
      //chunked queues, they grow without temporary copies, and can be
      //released gradually while building the final list:
      ChunkedQueue<HKLInfo> fams;
      ChunkedQueue<std::pair<std::uint32_t,HKL>> members;

      struct Pt { double d; double fsq; HKL hkl; };
      const std::size_t nbufmax = ( cfg.max_buffered_points
                                    ? cfg.max_buffered_points
                                    : (16u<<20) / sizeof(Pt) );
      std::vector<Pt> pts;
      {
        //Reserve for the estimated number of points (the F2 cut typically
        //removes some), or 0.5MB if the estimate is not available:
        const double est = estimateNHKLPoints( structureInfo, cfg );
        pts.reserve( static_cast<std::size_t>(
                       est > 0.0
                       ? ncmin( 1.05 * est + 64.0, double(nbufmax) )
                       : double( std::min<std::size_t>( nbufmax,
                                                   (1u<<19) / sizeof(Pt) ) ) ) );
      }

      //(reference dspacing, index in fams) of families from previous
      //buffers, sorted by dspacing:
      std::vector<std::pair<double,std::size_t>> famidx;

      //Families are matched against the values of their first member, but
      //finally get the average values of all members, calculated as first +
      //mean(member-first). The differences are exact (Sterbenz lemma), so the
      //result is in practice independent of the order of members, is exactly
      //the common value if all members agree, and never leaves their range:
      ChunkedQueue<PairDD> famdevsums;//(d,fsq) sums of member-first

      const double tol = cfg.merge_tolerance;
      auto isCompatible = [tol]( const Pt& p, const HKLInfo& hi )
      {
        return ( ncabs( p.d - hi.dspacing ) < tol * ( p.d + hi.dspacing )
                 && ncabs( p.fsq - hi.fsquared ) < tol * ( p.fsq + hi.fsquared ) );
      };

      auto mergeBuffer = [&]( bool last )
      {
        std::sort( pts.begin(), pts.end(),
                   []( const Pt& a, const Pt& b )
                   {
                     if ( a.d != b.d )
                       return a.d < b.d;
                     if ( a.fsq != b.fsq )
                       return a.fsq < b.fsq;
                     return a.hkl < b.hkl;
                   } );
        //Families created in this sweep have increasing dspacing, so those
        //compatible in dspacing with a given point are always a suffix of
        //fams, starting at iwin (which never decreases):
        const std::size_t nfam_prev = fams.size();
        std::size_t iwin = nfam_prev;
        for ( auto& p : pts ) {
          const std::size_t nofam = std::numeric_limits<std::size_t>::max();
          std::size_t ifam = nofam;
          if ( !famidx.empty() ) {
            //Families from previous buffers first (conservative search
            //window, isCompatible has the final say):
            auto it = std::lower_bound( famidx.begin(), famidx.end(),
                                        p.d * ( 1.0 - 3.0 * tol ),
                                        []( const std::pair<double,
                                            std::size_t>& e, double d )
                                        { return e.first < d; } );
            const double dmax = p.d * ( 1.0 + 3.0 * tol );
            for ( ; it != famidx.end() && it->first <= dmax; ++it ) {
              if ( isCompatible( p, fams[it->second] ) ) {
                ifam = it->second;
                break;
              }
            }
          }
          if ( ifam == nofam ) {
            while ( iwin < fams.size()
                    && !( ncabs( p.d - fams[iwin].dspacing )
                          < tol * ( p.d + fams[iwin].dspacing ) ) )
              ++iwin;
            for ( auto i : ncrange( iwin, fams.size() ) ) {
              if ( isCompatible( p, fams[i] ) ) {
                ifam = i;
                break;
              }
            }
          }
          if ( ifam != nofam ) {
            //Compatible with existing family, simply add HKL point to it.
            if ( bytes_per_family_nosymfill * fams.size()
                 + bytes_per_member_nosymfill * ( members.size() + 1 )
                 > cfg.max_bytes
                 && !env_ignorefsqcut )
              throwTooMuchMemory( cfg );
            HKLInfo& hi = fams[ifam];
            hi.multiplicity += 2;
            members.push_back( { static_cast<std::uint32_t>( ifam ), p.hkl } );
            famdevsums[ifam].first += p.d - hi.dspacing;
            famdevsums[ifam].second += p.fsq - hi.fsquared;
            continue;
          }
          //Not fitting in existing group, set up new.
          if ( bytes_per_family_nosymfill * ( fams.size() + 1 )
               + bytes_per_member_nosymfill * ( members.size() + 1 )
               > cfg.max_bytes
               && !env_ignorefsqcut )
            throwTooMuchMemory( cfg );
          members.push_back( { static_cast<std::uint32_t>( fams.size() ),
                               p.hkl } );
          HKLInfo hi;
          hi.multiplicity = 2;
          hi.fsquared = p.fsq;
          hi.dspacing = p.d;
          fams.push_back( hi );
          famdevsums.push_back( { 0.0, 0.0 } );
        }
        pts.clear();
        if ( last )
          return;
        //Update famidx with the new families (already sorted by dspacing):
        const auto nidx_prev = famidx.size();
        for ( auto i : ncrange( nfam_prev, fams.size() ) )
          famidx.emplace_back( fams[i].dspacing, i );
        std::inplace_merge( famidx.begin(), famidx.begin() + nidx_prev,
                            famidx.end() );
      };

      //Brute-force loop over h,k,l indices (skipping half, since (h,k,l) and
      //(-h,-k,-l) are always in the same family):
      for( int loop_h=0;loop_h<=precalc.max_h;++loop_h ) {
        for( int loop_k=(loop_h?-precalc.max_k:0);loop_k<=precalc.max_k;++loop_k ) {
          for( int loop_l=-precalc.max_l;loop_l<=precalc.max_l;++loop_l ) {
            if ( loop_h==0 && loop_k==0 && loop_l<=0)
              continue;

            //calculate squared wave number:
            const double ksq = detail_ksqFillHKLKernel( rec_lat, loop_h,
                                                        loop_k, loop_l );
            if ( !valueInInterval(precalc.ksq_preselect_interval,ksq))
              continue;

            if ( !fsqcalc.setKSq( ksq ) )
              continue;

            const double FSquared = fsqcalc.calc( loop_h, loop_k, loop_l );

            //skip weak or impossible reflections:
            if(FSquared<precalc.fsquarecut)
              continue;

            //Calculate d-spacing and recheck cut:
            const double dspacing = k2Pi / std::sqrt( ksq );

            if ( !valueInInterval( precalc.dcut_interval, dspacing ) )
              continue;

            pts.push_back( Pt{ dspacing, FSquared,
                               HKL( loop_h, loop_k, loop_l ) } );
            if ( pts.size() >= nbufmax )
              mergeBuffer( false );
          }//loop_l
        }//loop_k
      }//loop_h
      mergeBuffer( true );

      std::vector<Pt>().swap( pts );
      std::vector<std::pair<double,std::size_t>>().swap( famidx );

      //Use average values:
      nc_assert_always( famdevsums.size() == fams.size() );
      for ( auto i : ncrange( fams.size() ) ) {
        HKLInfo& hi = fams[i];
        const double n = 0.5 * hi.multiplicity;
        hi.dspacing += famdevsums[i].first / n;
        hi.fsquared += famdevsums[i].second / n;
      }
      famdevsums.clear();

      //Final |F|^2 cut:
      double fsqcut;
      {
        FSqCutHistogram hist;
        for ( auto i : ncrange( fams.size() ) ) {
          const HKLInfo& hi = fams[i];
          hist.add( hi.fsquared, hi.multiplicity * hi.dspacing * hi.fsquared );
        }
        fsqcut = finalFSquaredCut( hist, structureInfo, cfg,
                                   precalc.fsquarecut );
      }

      //Group the members by family (counting sort, releasing the input as we
      //go), and move the families to the list with sorted members, using the
      //first as representative:
      const std::size_t nfam = fams.size();
      nc_assert_always( members.size()
                        < std::numeric_limits<std::uint32_t>::max() );
      std::vector<std::uint32_t> pos( nfam + 1, 0 );
      for ( auto i : ncrange( members.size() ) )
        ++pos[ members[i].first + 1 ];
      for ( auto i : ncrange( nfam ) )
        pos[i+1] += pos[i];
      ChunkedQueue<HKL> flat( members.size() );
      while ( !members.empty() ) {
        auto& m = members.front();
        flat[ pos[m.first]++ ] = m.second;
        members.pop_front();
      }
      HKLList hkllist( HKLInfoType::ExplicitHKLs );
      std::vector<HKL> fammembers;
      for ( auto i : ncrange( nfam ) ) {
        //pos[i] is now the end of the members of family i:
        const std::size_t nm = pos[i] - ( i ? pos[i-1] : 0 );
        nc_assert( nm > 0 );
        fammembers.clear();
        for ( std::size_t j = 0; j < nm; ++j ) {
          fammembers.push_back( flat.front() );
          flat.pop_front();
        }
        HKLInfo& hi = fams.front();
        if ( !( hi.fsquared < fsqcut ) ) {
          std::sort( fammembers.begin(), fammembers.end() );
          hi.hkl = fammembers.front();
          hkllist.push_back( hi, fammembers.data() );
        }
        fams.pop_front();
      }

      if ( selected_hkl.has_value() ) {
        const HKL& sel = selected_hkl.value();
        const HKL msel( -sel.h, -sel.k, -sel.l );
        const bool inrange = isInDRange( rec_lat, precalc.dcut_interval, sel );
        return reduceToSelected( hkllist, sel, inrange,
                                 [&hkllist,&sel,&msel]( std::size_t i )
        {
          for ( auto j : ncrange( hkllist[i].multiplicity / 2 ) ) {
            const HKL& h = hkllist.explicitHKL( i, j );
            if ( h == sel || h == msel )
              return true;
          }
          return false;
        } );
      }

      //NB: Not sorting by dspace (InfoBuilder will anyway do it and it is
      //slightly complicated to do consistently).
      hkllist.shrink_to_fit();
      return hkllist;
    }
  }
}

namespace NCRYSTAL_NAMESPACE {
  namespace {
    HKLList calculateHKLPlanesWithSymEqRefl( const StructureInfo& structureInfo,
                                             const AtomInfoList& atomList,
                                             const FillHKLCfg& cfg,
                                             bool no_forceunitdebyewallerfactor,
                                             bool env_ignorefsqcut,
                                             const Optional<HKL>& selected_hkl )
    {
      nc_assert_always(structureInfo.spacegroup!=0);
      //Caller sets fsqcut_fraction to 0.0 if env_ignorefsqcut:
      nc_assert( !env_ignorefsqcut || cfg.fsqcut_fraction == 0.0 );

      const KSqCalc rec_lat = getKSqCalc( structureInfo );
      const RotMatrix rec_lat_approx = getReciprocalLatticeRot( structureInfo );
      EqRefl sym( InfoUtils::getSpaceGroupCandidateForHKLFromStructureInfo( structureInfo ) );
      auto sym_findrepval = [&sym]( int hh, int kk, int ll )
      {
        return sym.getEquivalentReflectionsRepresentativeValue(hh,kk,ll);
      };

      auto precalc = fillHKLPreCalc( structureInfo, atomList, cfg );
      if ( selected_hkl.has_value() ) {
        //(the family is found at its representative, so the reduced range
        //must include it):
        const HKL& sel = selected_hkl.value();
        reduceLoopRangeForSelection( precalc,
                                     sym_findrepval( sel.h, sel.k, sel.l ) );
      }
      FSquaredCalc fsqcalc( precalc, precalc.fsquarecut,
                            no_forceunitdebyewallerfactor );

      HKLList hkllist;
      if ( fsqcalc.empty() )
        return hkllist;//all elements have bcoh=0?
      FSqCutHistogram hist;

      //Self-check that the structure has the symmetry assumed by EqRefl for
      //the space group, by calculating F2 for all planes of groups with low
      //hkl indices. Differences above 1% (or tiny F2) indicate e.g. a wrong
      //space group. Very weak planes (e.g. near absences) are not checked,
      //since tiny deviations of atom positions affect them too much:
      const double f2max = fsqcalc.fsquaredUpperLimit();
      constexpr int symcheck_maxhkl = 4;
      constexpr double symcheck_minrelfsq = 5e-6;

      //We now conduct a brute-force loop over h,k,l indices, adding calculated
      //info in the following containers along the way. For reasons of symmetry
      //we ignore roughly half (but not all since the sym_key's might have sign
      //flips).

      //Loose ksq preselection on the loop hkl, to skip the costly EqRefl
      //lookup for most hkl points outside the range. Equivalent hkl points
      //have identical ksq up to rounding errors, so the slack guarantees
      //identical results to preselecting on the representative hkl only (the
      //upper value may be DBL_MAX, avoid overflow):
      const double ksq_up = precalc.ksq_preselect_interval.second;
      const PairDD ksq_loose_interval
        = { precalc.ksq_preselect_interval.first * ( 1.0 - 1e-5 ),
            ksq_up > 1e300 ? ksq_up : ksq_up * ( 1.0 + 1e-5 ) };

      for( int loop_h = 0 ; loop_h <= precalc.max_h; ++loop_h ) {
        for( int loop_k = (loop_h?-precalc.max_k:0); loop_k <= precalc.max_k; ++loop_k ) {
          for( int loop_l = -precalc.max_l; loop_l <= precalc.max_l; ++loop_l ) {

            if ( ! valueInInterval(
                     ksq_loose_interval,
                     NCRYSTAL_APPLY_C_NAMESPACE(detail_fillhkl_ksq_approx)(
                       &rec_lat_approx.rawData()[0], loop_h, loop_k, loop_l ) ) )
              continue;

            //Each family is handled once, at its representative (and never
            //(0,0,0)):
            if ( !sym.isRepresentative( loop_h, loop_k, loop_l )
                 || ( !loop_h && !loop_k && !loop_l ) )
              continue;
            const HKL sym_key( loop_h, loop_k, loop_l );

            //calculate squared wave number at the cost of a matrix
            //multiplication, and preselect on it:
            const double ksq = detail_ksqFillHKLKernel( rec_lat, sym_key.h,
                                                        sym_key.k, sym_key.l );
            if ( ! valueInInterval( precalc.ksq_preselect_interval , ksq ) )
              continue;

            if ( !fsqcalc.setKSq( ksq ) )
              continue;

            const double FSquared = fsqcalc.calc( sym_key.h, sym_key.k,
                                                  sym_key.l );

            //skip weak or impossible reflections:
            if(FSquared<precalc.fsquarecut)
              continue;

            //Calculate d-spacing and recheck cut:
            const double dspacing = k2Pi / std::sqrt( ksq );

            if ( !valueInInterval( precalc.dcut_interval, dspacing ) )
              continue;

            if ( bytes_per_family * ( hkllist.size() + 1 ) > cfg.max_bytes
                 && !env_ignorefsqcut )
              throwTooMuchMemory( cfg );

            HKLInfo entry;
            entry.dspacing = dspacing;
            entry.fsquared = FSquared;
            auto sym_list = sym.getEquivalentReflections( sym_key );
            entry.hkl = sym_list.front();
            entry.multiplicity = sym_list.size() * 2;
            if ( std::abs(sym_key.h) <= symcheck_maxhkl
                 && std::abs(sym_key.k) <= symcheck_maxhkl
                 && std::abs(sym_key.l) <= symcheck_maxhkl
                 && FSquared >= symcheck_minrelfsq * f2max ) {
              for ( auto& e : sym_list ) {
                const double f2 = fsqcalc.calc( e.h, e.k, e.l );
                if ( ncabs( f2 - FSquared ) > 0.01*ncmax( FSquared, 1e-4*f2max ) )
                  NCRYSTAL_THROW2(BadInput,"Crystal structure is not consistent"
                                  " with space group "<<structureInfo.spacegroup
                                  <<" (the planes "<<sym_key.h<<","<<sym_key.k
                                  <<","<<sym_key.l<<" and "<<e.h<<","<<e.k<<","
                                  <<e.l<<" should be symmetry-equivalent but"
                                  " have |F|^2 values of "<<FSquared<<" and "
                                  <<f2<<" barn)");
              }
            }
            hkllist.push_back( entry );
            hist.add( FSquared, entry.multiplicity * dspacing * FSquared );
          }//loop_l
        }//loop_k
      }//loop_h

      //Final |F|^2 cut:
      {
        const double fsqcut = finalFSquaredCut( hist, structureInfo, cfg,
                                                precalc.fsquarecut );
        hkllist.eraseFamiliesIf( [fsqcut]( const HKLInfo& hi )
                                 { return hi.fsquared < fsqcut; } );
      }

      if ( selected_hkl.has_value() ) {
        const HKL& sel = selected_hkl.value();
        const HKL rep1 = sym_findrepval( sel.h, sel.k, sel.l );
        const HKL rep2 = sym_findrepval( -sel.h, -sel.k, -sel.l );
        const bool inrange = isInDRange( rec_lat, precalc.dcut_interval,
                                         rep1 );
        return reduceToSelected( hkllist, sel, inrange,
                                 [&]( std::size_t i )
                                 {
                                   const HKL& h = hkllist[i].hkl;
                                   auto r = sym_findrepval( h.h, h.k, h.l );
                                   return r == rep1 || r == rep2;
                                 } );
      }

      //NB: Not sorting by dspace (InfoBuilder will anyway do it and it is
      //slightly complicated to do consistently).

      hkllist.shrink_to_fit();
      return hkllist;
    }
  }
}

NC::HKLList NC::calculateHKLPlanes( const StructureInfo& structureInfo,
                                    const AtomInfoList& atomList,
                                    FillHKLCfg cfg )
{
  if ( atomList.empty() )
    NCRYSTAL_THROW(BadInput,"calculateHKLPlanes needs a non-empty AtomInfoList");
  for ( auto& ai : atomList ) {
    if ( !ai.msd().has_value() ) {
      //NB: strictly not needed if coherent scat len of that entry is vanishing,
      //but for now we keep the requirement of always needing msd just to be
      //consistent (we could reconsider this):
      NCRYSTAL_THROW(BadInput,"calculateHKLPlanes needs an AtomInfoList"
                     " which includes mean-squared-displacements of all atoms");
    }
  }

  nc_assert_always(cfg.dcutoff>0.0&&cfg.dcutoff<cfg.dcutoffup);

  const bool env_ignorefsqcut = ncgetenv_bool("FILLHKL_IGNOREFSQCUT");
  if (env_ignorefsqcut)
    cfg.fsqcut_fraction = 0.0;

  if ( !( cfg.fsqcut_fraction >= 0.0 && cfg.fsqcut_fraction < 1.0 ) )
    NCRYSTAL_THROW(BadInput,"calculateHKLPlanes needs fsqcut_fraction in"
                   " [0,1)");

  bool no_forceunitdebyewallerfactor;
  if ( cfg.use_unit_debye_waller_factor.has_value() ) {
    //Caller requested behaviour:
    no_forceunitdebyewallerfactor = ! cfg.use_unit_debye_waller_factor.value();
  } else {
    //Fall-back to global default behaviour (which can be modified with env
    //var for historic reasons):
    no_forceunitdebyewallerfactor = !(ncgetenv_bool("FILLHKL_FORCEUNITDEBYEWALLERFACTOR"));
  }

  const Optional<HKL> selected_hkl = selectedHKLFromEnv();

  if ( structureInfo.spacegroup != 0 )
    return calculateHKLPlanesWithSymEqRefl( structureInfo, atomList, cfg,
                                            no_forceunitdebyewallerfactor,
                                            env_ignorefsqcut, selected_hkl );
  return calculateHKLPlanesNoSym( structureInfo, atomList, cfg,
                                  no_forceunitdebyewallerfactor,
                                  env_ignorefsqcut, selected_hkl );
}

NC::HKLListEstimate NC::estimateHKLList( const StructureInfo& si,
                                         double dcutoff, double dcutoffup )
{
#ifndef NDEBUG
  nc_assert_always( dcutoff > 0.0 && dcutoff < dcutoffup );
  nc_assert_always( si.volume > 0.0 );
#endif
  //Reciprocal lattice points with d in the range (k=1/d):
  const double kmin = 1.0 / dcutoffup;
  const double kmax = 1.0 / dcutoff;
  const double npts = ( 4.0 * kPi / 3.0 ) * si.volume
    * ( kmax * kmax * kmax - kmin * kmin * kmin );
  HKLListEstimate res;
  if ( si.spacegroup != 0 ) {
    //Families are the orbits under the Laue group, and the centring makes a
    //fraction of the points absent:
    const auto& sym = SGSymmetry::get(
      InfoUtils::getSpaceGroupCandidateForHKLFromStructureInfo( si ) );
    const double npg = static_cast<double>( sym.representatives().size() );
    const double nlaue = sym.isCentrosymmetric() ? npg : 2.0 * npg;
    const double ncentring
      = static_cast<double>( sym.centringVectors().size() );
    res.nfamilies = npts / ( nlaue * ncentring );
    res.bytes = bytes_per_family * res.nfamilies;
  } else {
    //Families are (h,k,l),(-h,-k,-l) pairs, with their (single) members
    //stored explicitly:
    res.nfamilies = 0.5 * npts;
    res.bytes = ( bytes_per_family_nosymfill + bytes_per_member_nosymfill )
      * res.nfamilies;
  }
  //Time: looping over the points, and calculating fsquared for each atom
  //position in each family (constants from fits to the stdlib):
  res.seconds = 6e-9 * npts + 1.5e-9 * si.n_positions * res.nfamilies;
  return res;
}

namespace NCRYSTAL_NAMESPACE {
  namespace {
    //Pairs (w/u,u) of the sums described for dcutoffForOmittedBraggFraction:
    //one per coherently scattering site (or atom, if its sites are unknown)
    //without anisotropic displacements, with u its msd, and for sites with
    //them, one per direction of an 8x8 Gauss-Legendre product rule in
    //cos(theta) and phi over an octant, with u=u(n) and w scaled by the
    //weight of the direction:
    SmallVector<PairDD,8> omittedBraggWeights( const AtomInfoList& atomList )
    {
      //8-point rule on [0,1] (points and weights summing to 1):
      SmallVector<PairDD,8> gl01;
      {
        const auto gl = gaussLegendreRule( 8 );
        for ( auto i : ncrange( gl.nhalf ) ) {
          gl01.emplace_back( 0.5 - 0.5 * gl.x[i], 0.5 * gl.w[i] );
          gl01.emplace_back( 0.5 + 0.5 * gl.x[i], 0.5 * gl.w[i] );
        }
      }
      SmallVector<PairDD,8> wu;
      auto add = [&wu]( double w, double u )
      {
        nc_assert_always( u > 0.0 );
        wu.emplace_back( w / u, u );
      };
      for ( auto& ai : atomList ) {
        const double b = ai.atomData().coherentScatLen() * ai.occupancy();
        if ( !( b * b > 0.0 ) )
          continue;
        nc_assert_always( ai.msd().has_value() );
        const double msd = ai.msd().value();
        if ( ai.sites().empty() ) {
          add( ai.unitCellPositions().size() * b * b, msd );
          continue;
        }
        for ( auto& site : ai.sites() ) {
          const double w = site.multiplicity * b * b;
          if ( !site.uijEigenvalues.has_value() ) {
            add( w, msd );
            continue;
          }
          const auto& l = site.uijEigenvalues.value();
          for ( auto& c : gl01 ) {
            const double csq = c.first * c.first;
            for ( auto& p : gl01 ) {
              const double s = std::sin( kPiHalf * p.first );
              const double ssq = s * s;
              add( w * c.second * p.second,
                   ( 1.0 - csq ) * ( ( 1.0 - ssq ) * l[0] + ssq * l[1] )
                   + csq * l[2] );
            }
          }
        }
      }
      return wu;
    }

    double omittedBraggFractionImpl( const SmallVector<PairDD,8>& wu,
                                  double dcutoff )
    {
      const double qsq = k4PiSq / ( dcutoff * dcutoff );
      double s = 0.0, wsum = 0.0;
      for ( auto& e : wu ) {
        s += e.first * std::exp( - e.second * qsq );
        wsum += e.first;
      }
      return wsum > 0.0 ? s / wsum : 0.0;
    }
  }
}

double NC::omittedBraggFraction( const AtomInfoList& atomList, double dcutoff )
{
#ifndef NDEBUG
  nc_assert_always( dcutoff > 0.0 );
#endif
  return omittedBraggFractionImpl( omittedBraggWeights( atomList ), dcutoff );
}

double NC::dcutoffForOmittedBraggFraction( const AtomInfoList& atomList, double eps )
{
#ifndef NDEBUG
  nc_assert_always( eps > 0.0 && eps < 1.0 );
#endif
  const auto wu = omittedBraggWeights( atomList );
  if ( wu.empty() )
    return kInfinity;
  auto fraction = [&wu]( double d )
  {
    return omittedBraggFractionImpl( wu, d );
  };
  //The fraction increases with d, so bisect (in log space):
  double dlow = 1e-4, dhigh = 1e4;
  if ( fraction( dlow ) >= eps )
    return dlow;
  if ( fraction( dhigh ) <= eps )
    return dhigh;
  for ( int i = 0; i < 100; ++i ) {
    const double dmid = std::sqrt( dlow * dhigh );
    if ( fraction( dmid ) > eps )
      dhigh = dmid;
    else
      dlow = dmid;
  }
  return dlow;
}

namespace NCRYSTAL_NAMESPACE {
  namespace {
    //Smallest dcutoff whose estimated time and memory are within the limits:
    double dcutoffForLimits( const StructureInfo& si, double seconds,
                             double bytes, double dcutoffup )
    {
      auto ok = [&]( double d )
      {
        const auto e = estimateHKLList( si, d, dcutoffup );
        return e.seconds <= seconds && e.bytes <= bytes;
      };
      double dlow = 1e-3;
      double dhigh = ncmin( 1e3, 0.5 * dcutoffup );
      if ( ok( dlow ) )
        return dlow;
      if ( !ok( dhigh ) )
        return dhigh;
      for ( int i = 0; i < 100; ++i ) {
        const double dmid = std::sqrt( dlow * dhigh );
        if ( ok( dmid ) )
          dhigh = dmid;
        else
          dlow = dmid;
      }
      return dhigh;
    }
  }
}

double NC::selectDCutoff( const StructureInfo& si, const AtomInfoList& atoms,
                          int elaslux, double dcutoffup )
{
  const auto cfg = ElasCfg::createConfig( elaslux );
  const double dsoft = dcutoffForLimits( si, cfg.soft_seconds, cfg.soft_bytes,
                                         dcutoffup );
  const double dhard = dcutoffForLimits( si, cfg.hard_seconds, cfg.hard_bytes,
                                         dcutoffup );
  //The estimate gets a safety factor of 0.8 (the |F|^2 cut is exact):
  const double dphys = dcutoffForOmittedBraggFraction(
    atoms, 0.8 * ( cfg.max_omitted_fraction - cfg.fsqcut_fraction ) );
  double d = ncmax( cfg.dcutoff_min, ncmax( dhard, ncmin( dsoft, dphys ) ) );
  const bool hardlimited = ( d > dphys && dhard > cfg.dcutoff_min
                             && d == dhard );
  {
    //Round to 3 significant digits, for readability:
    const double scale = std::pow( 10.0, 2.0 - std::floor( std::log10( d ) ) );
    d = std::round( d * scale ) / scale;
  }
  if ( hardlimited )
    NCRYSTAL_WARN("Automatically selected dcutoff of "<<fmt(d)<<" Aa (for"
                  " elaslux="<<elaslux<<") is limited by the allowed time and"
                  " memory, and leaves out about "
                  <<fmt(100.0*omittedBraggFraction(atoms,d),"%.2g")<<"% of"
                  " the Bragg cross section at short wavelengths. Consider a"
                  " higher elaslux value or an explicit dcutoff value.");
  if ( d >= dcutoffup )
    d = 0.5 * dcutoffup;
  return d;
}
