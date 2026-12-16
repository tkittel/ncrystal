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

#include "NCrystal/internal/vdos/NCVDOSToScatKnl.hh"
#include "NCrystal/internal/vdos/NCVDOSEval.hh"
#include "NCrystal/internal/vdos/NCVDOSGn.hh"
#include "NCrystal/internal/vdos/NCVDOSKnlGrid.hh"
#include "NCrystal/internal/vdos/NCVDOSExpand.hh"
#include "NCrystal/internal/vdos/NCVDOSAniso.hh"
#include "NCrystal/internal/vdos/NCVDOSDirSpectra.hh"
#include "NCrystal/internal/phys_utils/NCKinUtils.hh"
#include "NCrystal/internal/utils/NCString.hh"
#include "NCrystal/internal/utils/NCIter.hh"
#include "NCrystal/internal/utils/NCMsg.hh"
#include "NCrystal/internal/fact_utils/NCFactoryJobs.hh"
#include "NCrystal/internal/sab/NCSABUtils.hh"
#include "NCVDOSToScatKnl_FMA.hh"

namespace NC=NCrystal;
namespace NCV=NCrystal::VDOS;

namespace NCRYSTAL_NAMESPACE {
  namespace VDOS {
    namespace detail {
      static inline double stirlingsSeriesSum9thOrder(double);
      static VectD fillSABFromVDOS( const VDOSGn&, const double, const Cfg&,
                                    const DisplacementShapes*,
                                    const VectD&, const VectD&,
                                    const std::vector<PhononOrderScaling::Range>& );

      namespace {
        bool s_verbose()
        {
          static const bool b = ncgetenv_bool("DEBUG_PHONON");
          return b;
        }
      }
    }
  }
}

namespace NCRYSTAL_NAMESPACE {
  namespace VDOS {
    namespace {
      std::vector<PhononOrderScaling::Range>
      parsePhononOrderRanges( StrView sv )
      {
        std::vector<PhononOrderScaling::Range> v;
        for ( auto& e : sv.trimmed().split<4>(';') ) {
          if ( e.trimmed().empty() )
            continue;
          auto bad = [&sv]()
          {
            NCRYSTAL_THROW2( BadInput, "Invalid phonon order scaling: \""
                             << sv << "\" (expected ranges LOW-HIGH:FACTOR"
                             " or LOW-:FACTOR, separated by ';')" );
          };
          const auto parts = e.split<2>(':');
          if ( parts.size() != 2 )
            bad();
          const auto bounds = parts.front().split<2>('-');
          if ( bounds.size() != 2 )
            bad();
          auto parseOrder = [&bad]( StrView s )
          {
            std::uint64_t o = 0;
            if ( !safe_str2uint( s.trimmed(), o )
                 || o > std::numeric_limits<unsigned>::max() )
              bad();
            return static_cast<unsigned>( o );
          };
          PhononOrderScaling::Range r{ 0, NullOpt, 0.0 };
          r.low = parseOrder( bounds.front() );
          if ( !bounds.back().trimmed().empty() )
            r.high = parseOrder( bounds.back() );
          if ( !safe_str2dbl( parts.back().trimmed(), r.factor ) )
            bad();
          v.push_back( r );
        }
        return v;
      }

      double factorOfOrder( const std::vector<PhononOrderScaling::Range>& v,
                            unsigned n )
      {
        for ( auto& r : v )
          if ( n >= r.low && ( !r.high.has_value() || n <= r.high.value() ) )
            return r.factor;
        return 1.0;
      }
    }
  }
}

inline double NCV::detail::stirlingsSeriesSum9thOrder(double inv_n)
{
  //Calculate and return the sum_{k=0}^9{ gk/x^k }, needed to estimate
  //Stirling's series (see eq. 5.11.3 and 5.11.4 in
  //https://dlmf.nist.gov/5.11): Thus, pass in inv_n = 1/n and get back
  //1+1/(12n)+1/(288n^2)+... (up to terms with 1/n^9) from Stirling's
  //series, The result must be multiplied by sqrt(2pi*n)*(n/e)^n to provide
  //an estimate of the faculty of n ("n!"). Factors ci are taken from:
  //https://oeis.org/A001163 and https://oeis.org/A001164
  //
  //For arguments n>=9 this can be used to evaluate n! to a relative
  //precision of O(1e-13) or better.
  constexpr double c1 = 1./12.;
  constexpr double c2 = 1./288.;
  constexpr double c3 = -139./51840.;
  constexpr double c4 = -571./2488320.;
  constexpr double c5 = 163879./209018880.;
  constexpr double c6 = 5246819./75246796800.;
  constexpr double c7 = -534703531./902961561600.;
  constexpr double c8 = -4483131259./86684309913600.;
  constexpr double c9 = 432261921612371./514904800886784000.;
  //Horner's method with explicit for reproducibility and precision:
  double p = c9;
  p = ncfma( inv_n, p, c8 );
  p = ncfma( inv_n, p, c7 );
  p = ncfma( inv_n, p, c6 );
  p = ncfma( inv_n, p, c5 );
  p = ncfma( inv_n, p, c4 );
  p = ncfma( inv_n, p, c3 );
  p = ncfma( inv_n, p, c2 );
  p = ncfma( inv_n, p, c1 );
  return ncfma( inv_n, p, 1.0 );
}

NC::VectD
NCV::detail::fillSABFromVDOS( const VDOSGn& Gn_asym,
                              const double alpha2x,
                              const Cfg& cfg,
                              const DisplacementShapes* shapes,
                              const VectD& alphaGrid,
                              const VectD& betaGrid,
                              const std::vector<PhononOrderScaling::Range>& orderRanges )
{
  // Evaluate S(alpha,beta) from Sjolander's II.28, recast to alpha/beta
  // and excluding sigma*kT/4E from the definition of S.

  const unsigned maxOrder = Gn_asym.maxOrder().value();
  const double kT = Gn_asym.kT();
  nc_assert( kT > 0.0 );
  const auto nbeta = betaGrid.size();
  const auto nalpha = alphaGrid.size();
  VectD sab( nalpha * nbeta, 0.0);

  //Gn is only evaluated at energies E<=0, where it is never truncated, and
  //the gain side follows from detailed balance, S(alpha,+beta) =
  //exp(-beta)*S(alpha,-beta). Rows [0,ipos) have beta<=0 and are evaluated
  //at beta*kT, rows [ipos,nbeta) at -beta*kT (stored in reverse order, so
  //both are increasing grids):
  const std::size_t ipos = static_cast<std::size_t>
    ( std::upper_bound( betaGrid.begin(), betaGrid.end(), 0.0 )
      - betaGrid.begin() );
  VectD energies_nonpos, energies_mirrored, expmbeta;
  energies_nonpos.reserve( ipos );
  energies_mirrored.reserve( nbeta - ipos );
  expmbeta.reserve( nbeta - ipos );
  for ( auto i : ncrange( ipos ) )
    energies_nonpos.push_back( vectAt( betaGrid, i ) * kT );
  for ( std::size_t i = nbeta; i-- > ipos; )
    energies_mirrored.push_back( -vectAt( betaGrid, i ) * kT );
  for ( auto i : ncrange( ipos, nbeta ) )
    expmbeta.push_back( std::exp( -vectAt( betaGrid, i ) ) );
  nc_assert( nc_is_grid( energies_nonpos ) );
  nc_assert( energies_mirrored.empty() || nc_is_grid( energies_mirrored ) );
  VectD workbuf_gneval;
  VectD gneval_nonpos, gneval_mirrored;


  //Alpha-dependency is contained in f(x,n)=exp(-x)*x^n/n! where
  //x=alpha2x*alpha.  For n<stirling_threshold, f(x,n) are calculated
  //directly and recursively, using f(x,n)=f(x,n-1)*(x/n). For higher n,
  //this becomes numerically unstable and we instead use Stirling's series
  //to rewrite the factor of "n!" and evaluate f(x,n) directly. NB,
  //stirling_threshold should not be changed without validation: raise it
  //too much, and the direct method runs into issues at high n, decrease
  //it too much there will be precision (and speed) issues.
  //
  //The reason for picking 16 is that it seems the stirling formula as
  //implemented here reaches "a few ulps" precision at n=16, and
  //presumably it is better to switch to it as early as possible for
  //numerical stability (although pure computation speed considerations
  //would imply switching as late as possible).
  constexpr unsigned stirling_threshold = 16;//See comment ^^^
  auto x_vals = vectorTrf(alphaGrid,
                          [alpha2x](double alpha){ return alpha*alpha2x; } );
  auto expmhalfx_vals = vectorTrf(x_vals,
                                  [](double x){ return std::exp(-0.5*x); } );
  VectD logx_vals;
  if ( maxOrder >= stirling_threshold )
    logx_vals = vectorTrf(x_vals,
                          [](double x)
                          {
                            return NC::SAB::safeLogOrElse( x, -kInfinity );
                          });

  auto fxn_cache = expmhalfx_vals;//We apply half of the exp(-x) factor before
  //the x^n/n! factor is added, and the other
  //half of exp(-x) we add later. This is done
  //to extend range of valid x-values.
  VectD alpha_factors;
  alpha_factors.resize(x_vals.size());


  //Now we loop over phonon orders, n, and collect the alpha factors and Gn
  //values of up to vdosScatKnlChunkSize orders in small tables (zero outside
  //the windows of contributing entries), which are then added to the S-table
  //in one call (see vdosScatKnlAccumulateChunk). This bounds memory usage,
  //while avoiding a pass over the S-table for each order.
  constexpr unsigned kChunk = vdosScatKnlChunkSize;
  const std::size_t nalphaP = ( nalpha + 7 ) / 8 * 8;
  const std::size_t nbetaP = ( nbeta + 3 ) / 4 * 4;
  VectD chunk_af( kChunk * nalphaP );
  VectD chunk_ge( kChunk * nbetaP );
  std::vector<std::size_t> chunk_win( 4 * kChunk );
  unsigned nchunk = 0;
  auto flushChunk = [&]()
  {
    if ( nchunk )
      vdosScatKnlAccumulateChunk( sab.data(), nalpha, nbeta, chunk_af.data(),
                                  chunk_ge.data(), chunk_win.data(), nchunk );
    nchunk = 0;
  };

  Optional<AlphaWeights> alphaWeights;
  if ( shapes )
    alphaWeights.emplace( *shapes, x_vals, maxOrder, cfg );

  for ( unsigned n = 1; n <= maxOrder; ++n) {
    const double contribScaleFactor = factorOfOrder( orderRanges, n );
    nc_assert(contribScaleFactor>=0.0);

    //Prepare for Gn(beta)-evaluations:
    const double invn = 1.0/n;

    std::size_t ialphaB = 0;
    std::size_t ialphaE = nalpha;
    if ( alphaWeights.has_value() ) {
      //Anisotropic displacements: the weights inside the window of the order
      //come from AlphaWeights:
      const auto win = alphaWeights.value().window( n );
      ialphaB = win.ibegin;
      ialphaE = win.iend;
      for ( std::size_t i = ialphaB; i < ialphaE; ++i )
        vectAt( alpha_factors, i ) = win.values[i-ialphaB] * kT;
    } else {
      //Window [ialphaB,ialphaE) of alpha points inside the x-range of the order
      //(for fill_cut_factor*relcontriblvl, see Cfg); outside it the weights
      //are zero:
      const double cutfact = ( n <= 2 ? cfg.fill_cut_factor_g12
                               : cfg.fill_cut_factor );
      const auto xr = rangeXNexpMX( n, cfg.relcontriblvl * cutfact,
                                    cfg.range_accuracy );
      while ( ialphaB != ialphaE && vectAt(x_vals,ialphaB) < xr.first )
        ++ialphaB;
      while ( ialphaB != ialphaE && vectAt(x_vals,ialphaE-1) > xr.second )
        --ialphaE;

      //Preparation of f(x)=exp(-x)*x^n/n! is more tricky, due to reasons of
      //efficiency and numerical issues. As explained above, for orders below
      //stirling_threshold, we build up recursively, and above we use
      //Stirling's formula:
      if ( n < stirling_threshold ) {
        //for reasonably low orders we can build up slowly and cheaply (leaving
        //out of fxn_cache a final factor of expmhalfx for numerical stability):
        for (auto x : enumerate(x_vals) )
          vectAt(fxn_cache,x.idx) *= x.val*invn;
        for (auto fxn : enumerate(fxn_cache) )
          vectAt(alpha_factors,fxn.idx) = fxn.val * vectAt(expmhalfx_vals,fxn.idx) * kT;
      } else {
        //Very high order phonons, f(x) is non-zero at very high values of x, but
        //exp(-0.5*x) becomes 0, precluding the direct/cheap evaluation. Instead
        //we evaluate directly, with the help of Stirling's series for the
        //factorial, n!. Everything is suitably rearranged so cancellations happen
        //before the exponential is evaluated.
        const double gn = stirlingsSeriesSum9thOrder(invn);
        const double fact= kT * kInvSqrt2Pi/(std::sqrt(n)*gn);
        if (!fact)
          continue;//nothing can contribute at this order (should not happen?)
        const double logn = std::log(n);
        const double nAsDbl = static_cast<double>(n);
        for ( std::size_t i = ialphaB; i < ialphaE; ++i ) {
          const double exparg = ncfma( nAsDbl,
                                          vectAt(logx_vals,i) - logn + 1.0,
                                          -vectAt(x_vals,i) );
          nc_assert_always(exparg <= 708.0);
          vectAt(alpha_factors,i) = fact * std::exp(exparg);
        }
      }
    }

    //Evaluate Gn function (see above):
    Gn_asym.evalMany( n, energies_nonpos, gneval_nonpos, workbuf_gneval );
    if ( !energies_mirrored.empty() )
      Gn_asym.evalMany( n, energies_mirrored, gneval_mirrored,
                        workbuf_gneval );

    if ( ialphaB == ialphaE )
      continue;
    double * ge = chunk_ge.data() + nchunk * nbetaP;
    std::size_t ibetaB = nbeta;
    std::size_t ibetaE = 0;
    for ( std::size_t ibeta = 0; ibeta < nbeta; ++ibeta ) {
      //fixme: skip earlier if contribScaleFactor is 0
      const double gn
        = ( ibeta < ipos
            ? vectAt( gneval_nonpos, ibeta )
            : vectAt( gneval_mirrored, nbeta - 1 - ibeta )
              * vectAt( expmbeta, ibeta - ipos ) );
      const double Gn_asym_eval = contribScaleFactor * gn;
      if ( Gn_asym_eval > 0.0 ) {
        ge[ibeta] = Gn_asym_eval;
        if ( ibetaB == nbeta )
          ibetaB = ibeta;
        ibetaE = ibeta + 1;
      } else {
        ge[ibeta] = 0.0;
      }
    }//beta loop
    if ( ibetaB >= ibetaE )
      continue;
    std::fill( ge + nbeta, ge + nbetaP, 0.0 );
    double * af = chunk_af.data() + nchunk * nalphaP;
    std::fill( af, af + nalphaP, 0.0 );
    std::copy( alpha_factors.begin() + ialphaB,
               alpha_factors.begin() + ialphaE, af + ialphaB );
    std::size_t * w = chunk_win.data() + 4 * nchunk;
    w[0] = ialphaB;
    w[1] = ialphaE;
    w[2] = ibetaB;
    w[3] = ibetaE;
    if ( ++nchunk == kChunk )
      flushChunk();
  }//phonon order loop
  flushChunk();

  return sab;
}

namespace NCRYSTAL_NAMESPACE {
  namespace VDOS {
    namespace {
      //Warns if the spectra are less anisotropic than the shapes: the ratio
      //of the largest to the smallest msd of the principal axes of a site
      //more than 1e-3 below that of its shape. With a hint if a higher
      //vdoslux might do better.
      void warnIfLessAnisotropic( const VDOSData& vd,
                                  const DirectionalSpectra& dirs,
                                  bool higher_vdoslux_might_help )
      {
        constexpr double kkk = 1e-3;
        const double asked = dirs.msdRatioAsked;
        const double used = dirs.msdRatioUsed;
        if ( used > ( 1.0 - kkk ) * asked )
          return;
        NCRYSTAL_WARN("Anisotropic displacements (uij) of the element with"
                      " mass "<<vd.elementMassAMU()<<" can not be fully"
                      " reproduced from its VDOS at "<<vd.temperature()
                      <<": in inelastic scattering the largest principal"
                      " mean-squared displacement is "<<fmt(used,"%.3g")
                      <<" times the smallest instead of "
                      <<fmt(asked,"%.3g")
                      <<( higher_vdoslux_might_help
                          ? ". A higher vdoslux value might help." : "" ));
      }
    }
  }
}

NC::SAB::ScatKnlData
NCV::createScatteringKernel( const VDOSData& vdosdata,
                             VDOSLux vdoslux_requested,
                             Optional<NeutronEnergy> targetEmax_requested,
                             const PhononOrderScaling& orderScaling,
                             Optional<DisplacementShapesPtr> shapes )
{
  //(the 100..106 flag of vdoslux only affects the inputs, cf. VDOSLux)
  nc_assert_always( vdoslux_requested == vdoslux_requested.expansionLux() );
  const auto cfg = createConfig( vdoslux_requested );
  //Atoms with a triaxial site might use a lower level:
  auto isTriaxial = []( const DisplacementShapes::Entry& e )
  {
    return e.l[0] < e.l[1] && e.l[1] < e.l[2];
  };
  const bool anyTriaxial
    = ( shapes.has_value()
        && std::any_of( shapes.value().shapes().entries().begin(),
                        shapes.value().shapes().entries().end(),
                        isTriaxial ) );
  const VDOSLux vdoslux = ( anyTriaxial && cfg.aniso_triaxial_lvl.has_value()
                            ? VDOSLux( static_cast<int>
                                       ( cfg.aniso_triaxial_lvl.value() ) )
                            : vdoslux_requested );
  //With anisotropic displacements, S(alpha,beta) is the weighted sum of
  //ordinary (isotropic) expansions of the spectra seen at a few orientations
  //(see NCVDOSDirSpectra.hh), filled into one table. Shapes more anisotropic
  //than the spectrum allows give less anisotropy, and a warning:
  DirectionalSpectra dirs;
  if ( shapes.has_value() ) {
    VDOSEval validated( vdosdata );//BadInput for unusable spectra
    const auto npts = cfg.aniso_npoints_triaxial;
    const auto sh = shapes.value().shapes().entries();
    dirs = createDirectionalSpectra( vdosdata, shapes.value().shapes(), npts );
    //Treating all sites together can be out of reach where treating each
    //by itself (at higher vdoslux) is not, unless the two are the same (a
    //single uniaxial shape):
    const bool triaxial = ( sh.front().l[0] < sh.front().l[1]
                            && sh.front().l[1] < sh.front().l[2] );
    warnIfLessAnisotropic( vdosdata, dirs, !npts.has_value()
                           && ( sh.size() > 1 || triaxial ) );
  }
  const bool summed = dirs.entries.size() > 1;

  //Expand VDOS to Gn functions:
  std::vector<GnExpansion> expansions;
  if ( summed ) {
    expansions.reserve( dirs.entries.size() );
    for ( auto& e : dirs.entries )
      expansions.push_back( expandVDOSToGnFcts( e.vdos, vdoslux,
                                                targetEmax_requested ) );
  } else {
    expansions.push_back( expandVDOSToGnFcts( vdosdata, vdoslux,
                                              targetEmax_requested ) );
  }
  //The grids are those of the middle spectrum (by relative msd), with the
  //alpha range and the kinematic beta range of all (far tails of the others
  //beyond its beta grid are dropped). Grid errors are then as for isotropic
  //kernels, except for the far tails of the energy change at 0.5-2 eV (about
  //2 times larger, up to 5). Merging the grids of all spectra was tried: it
  //halves the cross section errors, does not cure those tails, and costs
  //10-30% creation time:
  auto& gnexpn = vectAt( expansions, expansions.size() / 2 );
  for ( auto& e : expansions ) {
    gnexpn.sabRange = gnexpn.sabRange.getUnion( e.sabRange );
    if ( e.suggestedEmax < gnexpn.suggestedEmax )
      gnexpn.suggestedEmax = e.suggestedEmax;
  }

  //Setup the alpha/beta grids. The grid-spacing is not even, rather it attempts
  //to best accomodate features of the distributions:

  VectD alphaGrid, betaGrid;
  std::tie( alphaGrid, betaGrid )
    = VDOS::determineAlphaBetaGridFromGn( gnexpn, gnexpn.cfg.grid_nalpha,
                                          gnexpn.cfg.grid_nbeta,
                                          gnexpn.cfg.grid_max_alpha_ratio );

  nc_assert_always(nc_is_grid(alphaGrid));
  nc_assert_always(nc_is_grid(betaGrid));
  nc_assert_always(alphaGrid.front()==0.0);

  //All done, now all that remains is to go through the (alpha,beta) pts in the
  //grid and use Sjolander's II.28 equation to calculate S(alpha,beta) there as
  //the sum of individual phonon orders:

  const auto orderRanges = orderScaling.createRanges();
  VectD sab;
  unsigned max_phonon_order = 0;
  bool last_order_removed = false;
  for ( auto i : ncrange( expansions.size() ) ) {
    auto& e = vectAt( expansions, i );
    const unsigned nmax = e.Gn.maxOrder().value();
    max_phonon_order = std::max<unsigned>( max_phonon_order, nmax );
    if ( factorOfOrder( orderRanges, nmax ) == 0.0 )
      last_order_removed = true;
    auto s = detail::fillSABFromVDOS( e.Gn, e.alpha2x, e.cfg, nullptr,
                                      alphaGrid, betaGrid, orderRanges );
    if ( !summed ) {
      sab = std::move( s );
      break;
    }
    if ( sab.empty() )
      sab.assign( s.size(), 0.0 );
    const double w = vectAt( dirs.entries, i ).weight;
    for ( auto j : ncrange( s.size() ) )
      vectAt( sab, j ) += w * vectAt( s, j );
  }

  //Type of SABData.suggestedEmax is unfortunately double and not NeutronEnergy:
  double suggestedEmax = gnexpn.suggestedEmax.dbl();

  if ( last_order_removed ) {
    //Caller might have essentially removed the last order(s), so it is unknown
    //how far the kernel can be used.
    suggestedEmax = 0.0;
  }

  if (detail::s_verbose())
    NCRYSTAL_MSG("VDOS2SK created SK with vdos expansion order N="
                 <<max_phonon_order<<", Emax="<<suggestedEmax
                 <<"eV, nalpha="<<alphaGrid.size()
                 << " nbeta="<<betaGrid.size());

  SAB::ScatKnlData out;
  out.alphaGrid = std::move(alphaGrid);
  out.betaGrid  = std::move(betaGrid);
  out.sab       = std::move(sab);
  out.temperature = vdosdata.temperature();
  out.boundXS = vdosdata.boundXS();
  out.elementMassAMU = vdosdata.elementMassAMU();
  out.knltype = SAB::ScatKnlData::KnlType::SAB;
  out.suggestedEmax = suggestedEmax;
  return out;
}

NCV::PhononOrderScaling::PhononOrderScaling( const std::string& str )
{
  auto v = parsePhononOrderRanges( str );
  for ( auto& r : v ) {
    if ( !( r.low >= 1 ) || ( r.high.has_value() && r.high.value() < r.low ) )
      NCRYSTAL_THROW2( BadInput, "Invalid phonon order range: "
                       << r.low << "-"
                       << ( r.high.has_value() ? std::to_string( r.high.value() )
                            : std::string() ) );
    if ( !( r.factor >= 0.0 ) || !std::isfinite( r.factor ) )
      NCRYSTAL_THROW2( BadInput, "Invalid phonon order scale factor: "
                       << r.factor );
    if ( r.factor == 0.0 )
      r.factor = 0.0;//no -0
  }
  std::sort( v.begin(), v.end(), []( const Range& a, const Range& b )
                                 { return a.low < b.low; } );
  std::vector<Range> res;
  for ( auto& r : v ) {
    if ( !res.empty() ) {
      auto& prev = res.back();
      if ( !prev.high.has_value() || prev.high.value() >= r.low )
        NCRYSTAL_THROW( BadInput, "Overlapping phonon order ranges" );
      if ( prev.factor == r.factor && prev.high.value() + 1 == r.low ) {
        prev.high = r.high;//merge adjacent ranges with equal factors
        continue;
      }
    }
    res.push_back( r );
  }
  std::ostringstream ss;
  for ( auto& r : res ) {
    if ( r.factor == 1.0 )
      continue;
    if ( ss.tellp() > 0 )
      ss << ';';
    ss << r.low << '-';
    if ( r.high.has_value() )
      ss << r.high.value();
    ss << ':' << fmt( r.factor );
  }
  m_str = ss.str();
}

std::vector<NCV::PhononOrderScaling::Range>
NCV::PhononOrderScaling::createRanges() const
{
  return parsePhononOrderRanges( m_str );
}
