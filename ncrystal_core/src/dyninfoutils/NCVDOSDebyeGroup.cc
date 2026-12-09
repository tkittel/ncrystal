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

#include "NCrystal/internal/dyninfoutils/NCVDOSDebyeGroup.hh"
#include "NCrystal/internal/dyninfoutils/NCDynInfoUtils.hh"
#include "NCrystal/internal/dyninfoutils/NCVDOSDebyeAniso.hh"
#include "NCrystal/internal/phys_utils/NCDebyeMSD.hh"
#include "NCrystal/internal/vdos/NCVDOSDebyeXS.hh"
#include "NCrystal/internal/sab/NCSABFactory.hh"
#include "NCrystal/internal/fact_utils/NCFactoryUtils.hh"
#include "NCrystal/internal/fact_utils/NCFactoryJobs.hh"
#include "NCrystal/internal/utils/NCMath.hh"
#include "NCrystal/internal/utils/NCString.hh"
#include "NCrystal/internal/utils/NCFastSearch.hh"

namespace NC = NCrystal;
namespace NCDI = NCrystal::DynInfoUtils;

namespace NCRYSTAL_NAMESPACE {
  namespace DynInfoUtils {
    namespace {
      //(1-3/neff)^2 (0 for neff<=3):
      double neffFactor( double neff )
      {
        nc_assert_always( neff >= 1.0 - 1e-9 );
        return ncsquare( ncmax( 0.0, 1.0 - 3.0 / neff ) );
      }
    }
  }
}

double NCDI::VDOSDebyeGroupData::tolerance( VDOS::VDOSLux vdoslux,
                                            double neff )
{
  static constexpr double tol[6] = { 0.6, 0.4, 0.25, 0.16, 0.1, 0.06 };
  return tol[std::min<unsigned>( 5u, vdoslux.lvl() )] * neffFactor( neff );
}

bool NCDI::VDOSDebyeGroupData::lowersLevels( double neff )
{
  return neff > 3.0;
}

double NCDI::VDOSDebyeGroupData::effectiveNumberOfEntries( const VecEntries& v )
{
  StableSum s, s2;
  for ( auto& e : v ) {
    s.add( e.scale );
    s2.add( e.scale * e.scale );
  }
  nc_assert_always( s2.sum() > 0.0 );
  return ncsquare( s.sum() ) / s2.sum();
}

namespace NCRYSTAL_NAMESPACE {
  namespace DynInfoUtils {
    namespace {

      //An entry with its scale w and x=log(msd):
      struct Pt { std::size_t idx; double w, x; };

      void validateEntries( const std::vector<DebyeTempAndScale>& entries,
                            Temperature temp, AtomMass mass )
      {
        temp.validate();
        mass.validate();
        if ( entries.empty() )
          NCRYSTAL_THROW( BadInput, "VDOSDebyeGroupData: no entries" );
        for ( auto& e : entries ) {
          e.debyeTemperature.validate();
          if ( !( e.scale > 0.0 && std::isfinite( e.scale ) ) )
            NCRYSTAL_THROW2( BadInput, "VDOSDebyeGroupData: invalid scale (must"
                             " be positive and finite): " << e.scale );
        }
      }

      //Cache key: vdoslux, knllux, T, M, and (TDebye,normalised scale,shapes)
      //of each entry, sorted. Entries with equal TDebye and scale are ordered
      //by the content of their shapes (their unique IDs would make the order,
      //and so the summation order, depend on the history of the process):
      struct VDGKeyEntry {
        double td, scale;
        Optional<VDOS::DisplacementShapesPtr> shapes;
        std::uint64_t uid() const
        {
          return shapes.has_value() ? shapes.value().getUniqueID().value : 0;
        }
        bool operator<( const VDGKeyEntry& o ) const
        {
          if ( td != o.td )
            return td < o.td;
          if ( scale != o.scale )
            return scale < o.scale;
          if ( uid() == o.uid() )
            return false;
          if ( shapes.has_value() != o.shapes.has_value() )
            return !shapes.has_value();
          auto a = shapes.value().shapes().entries();
          auto b = o.shapes.value().shapes().entries();
          auto lt = []( const VDOS::DisplacementShapes::Entry& x,
                        const VDOS::DisplacementShapes::Entry& y )
          {
            return ( x.weight != y.weight ? x.weight < y.weight : x.l < y.l );
          };
          if ( std::lexicographical_compare( a.begin(), a.end(),
                                             b.begin(), b.end(), lt ) )
            return true;
          if ( std::lexicographical_compare( b.begin(), b.end(),
                                             a.begin(), a.end(), lt ) )
            return false;
          return uid() < o.uid();//equal content (only if evicted from cache)
        }
      };
      using VDGKey = std::tuple<int,int,double,double,
                                std::vector<VDGKeyEntry>>;

      //Grid of PartsSampling: kPartsPerDecade energies per decade in
      //[1e-6,100] eV:
      constexpr double kPartsLogE0 = -13.815510557964274;//log(1e-6)
      constexpr std::size_t kPartsNE
        = 8 * VDOSDebyeGroupData::PartsSampling::kPartsPerDecade + 1;
      double partsDLogE()
      {
        return std::log( 10.0 )
          / VDOSDebyeGroupData::PartsSampling::kPartsPerDecade;
      }

      //Debye temperatures of clusters of entries, from their mean msd
      //(weighted by scale), or their own for single entries, and their
      //summed scales:
      std::pair<std::vector<DebyeTemperature>,VectD>
      clusterModels( const std::vector<DebyeTempAndScale>& entries,
                     const std::vector<std::vector<std::size_t>>& clusters,
                     Temperature temp, AtomMass mass )
      {
        std::pair<std::vector<DebyeTemperature>,VectD> res;
        for ( auto& c : clusters ) {
          StableSum w, wmsd;
          for ( auto i : c ) {
            w.add( entries[i].scale );
            wmsd.add( entries[i].scale
                      * debyeIsotropicMSD( entries[i].debyeTemperature,
                                           temp, mass ) );
          }
          res.second.push_back( w.sum() );
          res.first.push_back( c.size() == 1
                               ? entries[c.front()].debyeTemperature
                               : debyeTempFromIsotropicMSD( wmsd.sum() / w.sum(),
                                                            temp, mass ) );
        }
        return res;
      }

      //Groups with entries with shapes, sampled by parts (see
      //VDOSDebyeGroupData::PartsSampling):
      shared_obj<const VDOSDebyeGroupData>
      createByParts( VDOS::VDOSLux vdoslux, int knllux, Temperature temp,
                     AtomMass mass,
                     const std::vector<DebyeTempAndScale>& orig_entries,
                     const std::vector<DebyeTempAndScale>& split_entries )
      {
        using GD = VDOSDebyeGroupData;
        const double thin_reltol = 2.5e-5;
        //Levels of all kernels (see lowersLevels):
        const bool lw
          = GD::lowersLevels( GD::effectiveNumberOfEntries( split_entries ) );
        auto lower = []( int l ) { return l > 1 ? ncmax( 1, l - 2 ) : l; };
        const int lv = static_cast<int>( vdoslux.lvl() );
        const VDOS::VDOSLux vdoslux_c
          = lw ? vdoslux.reduceLvl( static_cast<unsigned>( lv - lower( lv ) ) )
               : vdoslux;
        const int knllux_c = lw ? lower( knllux ) : knllux;

        //Cross sections of the entries without shapes, and the parts of
        //those with:
        std::vector<DebyeTempAndScale> iso_entries, shape_entries;
        for ( auto& e : orig_entries )
          ( e.shapes.has_value() ? shape_entries : iso_entries ).push_back( e );
        std::vector<IsoXSTable> iso_tables( iso_entries.size() );
        std::vector<VDOSDebyeAxesXS> shape_xs( shape_entries.size() );
        {
          FactoryJobs jobs;
          for ( auto i : ncrange( iso_entries.size() ) ) {
            const auto tdi = iso_entries[i].debyeTemperature;
            IsoXSTable * out = &iso_tables[i];
            jobs.queue( [out,tdi,temp,mass,thin_reltol]()
            {
              *out = thinIsoXSTable( VDOS::VDOSDebyeXS( tdi, temp, mass )
                                     .createXSTabulation(), thin_reltol );
            } );
          }
          for ( auto i : ncrange( shape_entries.size() ) ) {
            const auto tdi = shape_entries[i].debyeTemperature;
            const auto shapes = shape_entries[i].shapes.value();
            VDOSDebyeAxesXS * out = &shape_xs[i];
            jobs.queue( [out,tdi,temp,mass,thin_reltol,shapes]()
            {
              *out = createVDOSDebyeAxesXS( tdi, temp, mass, shapes.shapes() );
              for ( auto& t : out->onePhonon )
                t = thinIsoXSTable( t, thin_reltol );
              out->multiPhonon = thinIsoXSTable( out->multiPhonon,
                                                 thin_reltol );
              for ( auto& m : out->multiPhononModels )
                m.xs = thinIsoXSTable( m.xs, thin_reltol );
            } );
          }
          jobs.waitAll();
        }

        //Clusters of the entries without shapes, and of the multi-phonon
        //models of those with:
        std::vector<DebyeTempAndScale> mp_entries;
        std::vector<std::pair<std::size_t,std::size_t>> mp_src;//entry,model
        for ( auto i : ncrange( shape_entries.size() ) ) {
          const auto& models = vectAt( shape_xs, i ).multiPhononModels;
          for ( auto j : ncrange( models.size() ) ) {
            const auto& m = vectAt( models, j );
            mp_entries.push_back( { shape_entries[i].scale * m.weight,
                                    m.debyeTemperature } );
            mp_src.emplace_back( i, j );
          }
        }
        std::vector<std::vector<std::size_t>> iso_clusters;
        if ( !iso_entries.empty() )
          iso_clusters = GD::clusterEntries
            ( iso_entries, temp, mass,
              GD::tolerance( vdoslux, GD::effectiveNumberOfEntries( iso_entries ) ) );
        const auto mp_clusters = GD::clusterEntries
          ( mp_entries, temp, mass,
            GD::tolerance( vdoslux, GD::effectiveNumberOfEntries( mp_entries ) ) );
        const auto iso_models = clusterModels( iso_entries, iso_clusters,
                                               temp, mass );
        const auto mp_models = clusterModels( mp_entries, mp_clusters,
                                              temp, mass );

        //Sampling models of the clusters as jobs (without the one-phonon
        //order for the multi-phonon ones):
        const std::size_t nci = iso_clusters.size(), ncm = mp_clusters.size();
        std::vector<std::shared_ptr<const SAB::SABExtended>> sabexts( nci + ncm );
        {
          FactoryJobs jobs;
          for ( auto ic : ncrange( nci + ncm ) ) {
            const bool multi = ( ic >= nci );
            const auto tdc = ( multi ? mp_models.first[ic - nci]
                               : iso_models.first[ic] );
            std::shared_ptr<const SAB::SABExtended> * out = &sabexts[ic];
            jobs.queue( [out,tdc,temp,mass,vdoslux_c,knllux_c,multi]()
            {
              KernelOptions opts( vdoslux_c.expansionLux() );
              if ( multi )
                opts.orderScaling = VDOS::PhononOrderScaling( "1-1:0" );
              auto sabdata
                = extractSABDataFromVDOSDebyeModel( tdc, temp, SigmaBound{ 1.0 },
                                                    mass, opts );
              *out = SAB::createSABExtendedWithCache
                ( knllux_c, std::move( sabdata ),
                  debyeEffectiveTemperature( tdc, temp ), nullptr,
                  SAB::SABExtended::SupportXS::NO );
            } );
          }
          jobs.waitAll();
        }
        using Parts = std::vector<std::pair<double,const IsoXSTable*>>;
        //Cross sections of the clusters:
        std::vector<IsoXSTable> cl_tables;
        for ( auto& c : iso_clusters ) {
          Parts pp;
          for ( auto i : c )
            pp.emplace_back( iso_entries[i].scale, &iso_tables[i] );
          cl_tables.push_back( thinIsoXSTable( mergeIsoXSTables( pp ),
                                               thin_reltol ) );
        }
        for ( auto& c : mp_clusters ) {
          Parts pp;
          for ( auto i : c ) {
            const auto& src = vectAt( mp_src, i );
            const auto& sx = vectAt( shape_xs, src.first );
            pp.emplace_back( mp_entries[i].scale,
                             &vectAt( sx.multiPhononModels, src.second ).xs );
          }
          cl_tables.push_back( thinIsoXSTable( mergeIsoXSTables( pp ),
                                               thin_reltol ) );
        }
        auto makeClusters = [&sabexts,&cl_tables]
          ( const std::vector<std::vector<std::size_t>>& cl,
            const std::pair<std::vector<DebyeTemperature>,VectD>& models,
            std::size_t offset )
        {
          std::vector<GD::Cluster> res;
          for ( auto ic : ncrange( cl.size() ) )
            res.push_back( { cl[ic].size(), models.second[ic], models.first[ic],
                             IsoXSEvaluator( std::move( cl_tables[offset + ic] ) ),
                             std::move( sabexts[offset + ic] ) } );
          return res;
        };
        auto iso_cls = makeClusters( iso_clusters, iso_models, 0 );
        auto parts = std::make_unique<GD::PartsSampling>();
        parts->multiPhononClusters = makeClusters( mp_clusters, mp_models, nci );

        //The one-phonon samplers and their cross sections:
        Parts one_parts;
        for ( auto i : ncrange( shape_entries.size() ) ) {
          const auto& sx = shape_xs[i];
          for ( auto a : ncrange( sx.axes.size() ) ) {
            parts->onePhonon.emplace_back( sx.axes[a].debyeTemperature, temp,
                                           mass,
                                           shape_entries[i].debyeTemperature,
                                           sx.dwTerms[a] );
            one_parts.emplace_back( shape_entries[i].scale * sx.axes[a].weight,
                                    &sx.onePhonon[a] );
          }
        }
        for ( auto& p : one_parts )
          parts->onePhononXS.emplace_back( scaleIsoXSTable( *p.second, 1.0,
                                                            p.first ) );
        //All multi-phonon parts, and the total cross section:
        IsoXSTable total;
        {
          Parts pp, ppm;
          for ( auto i : ncrange( shape_entries.size() ) )
            ppm.emplace_back( shape_entries[i].scale, &shape_xs[i].multiPhonon );
          parts->multiPhononXS.emplace( thinIsoXSTable( mergeIsoXSTables( ppm ),
                                                        thin_reltol ) );
          for ( auto i : ncrange( iso_entries.size() ) )
            pp.emplace_back( iso_entries[i].scale, &iso_tables[i] );
          for ( auto& p : ppm )
            pp.push_back( p );
          for ( auto& p : one_parts )
            pp.push_back( p );
          total = thinIsoXSTable( mergeIsoXSTables( pp ), thin_reltol );
        }
        //Cumulative upper bounds of the cross sections of the parts per grid
        //cell: the maximum over 17 points of the cell, plus 2%:
        const std::size_t np = nci + 1 + one_parts.size();
        parts->nParts = np;
        parts->cumulBound.reserve( ( kPartsNE - 1 ) * np );
        const double dl = partsDLogE();
        VectD vmax( np );
        auto partXS = [&]( std::size_t ip, double e )
        {
          if ( ip < nci )
            return iso_cls[ip].xs.value().eval( e );
          if ( ip == nci )
            return parts->multiPhononXS.value().eval( e );
          return parts->onePhononXS[ip - nci - 1].eval( e );
        };
        for ( auto ic : ncrange( kPartsNE - 1 ) ) {
          std::fill( vmax.begin(), vmax.end(), 0.0 );
          for ( unsigned k = 0; k <= 16; ++k ) {
            const double e = std::exp( kPartsLogE0 + ( ic + k / 16.0 ) * dl );
            for ( auto ip : ncrange( np ) )
              vmax[ip] = ncmax( vmax[ip], partXS( ip, e ) );
          }
          double c = 0.0;
          for ( auto v : vmax )
            parts->cumulBound.push_back( c += 1.02 * v );
        }
        PairDD tdrange{ kInfinity, -kInfinity };
        for ( auto& e : split_entries ) {
          tdrange.first = ncmin( tdrange.first, e.debyeTemperature.dbl() );
          tdrange.second = ncmax( tdrange.second, e.debyeTemperature.dbl() );
        }
        return makeSO<VDOSDebyeGroupData>( temp, mass, orig_entries.size(),
                                           tdrange, std::move( total ),
                                           std::move( iso_cls ),
                                           std::move( parts ) );
      }

      shared_obj<const VDOSDebyeGroupData> createNoCache( const VDGKey& key )
      {
        const VDOS::VDOSLux vdoslux( std::get<0>( key ) );
        const int knllux = std::get<1>( key );
        const Temperature temp{ std::get<2>( key ) };
        const AtomMass mass{ std::get<3>( key ) };
        using GD = VDOSDebyeGroupData;
        //The entries after splitting those with shapes (orig_entries[i]
        //becoming those from first_idx[i]):
        std::vector<DebyeTempAndScale> orig_entries, entries;
        std::vector<std::size_t> first_idx;
        for ( auto& e : std::get<4>( key ) ) {
          orig_entries.push_back( { e.scale, DebyeTemperature{ e.td },
                                    e.shapes } );
          first_idx.push_back( entries.size() );
          for ( auto& se : GD::splitEntries( { orig_entries.back() }, temp,
                                             mass ) )
            entries.push_back( se );
        }
        for ( auto& e : orig_entries )
          if ( e.shapes.has_value() )
            return createByParts( vdoslux, knllux, temp, mass, orig_entries,
                                  entries );
        const double tol
          = GD::tolerance( vdoslux, GD::effectiveNumberOfEntries( entries ) );
        const auto clusters = GD::clusterEntries( entries, temp, mass, tol );
        const auto nc = clusters.size();

        //Debye temperature of each cluster, from its mean msd (weighted by
        //scale), or its own for single entries:
        std::vector<DebyeTemperature> td;
        VectD wc;
        for ( auto& c : clusters ) {
          StableSum w, wmsd;
          for ( auto i : c ) {
            w.add( entries[i].scale );
            wmsd.add( entries[i].scale
                      * debyeIsotropicMSD( entries[i].debyeTemperature,
                                           temp, mass ) );
          }
          wc.push_back( w.sum() );
          td.push_back( c.size() == 1
                        ? entries[c.front()].debyeTemperature
                        : debyeTempFromIsotropicMSD( wmsd.sum() / w.sum(),
                                                     temp, mass ) );
        }

        //Expensive work as jobs: cross section tables of all entries (thinned,
        //so merging is cheap), and the sampling models (expansions of the
        //Debye models of the clusters). Thinning twice with reltol 2.5e-5
        //keeps cluster tables within 5e-5 of the exact sums:
        const double thin_reltol = 2.5e-5;
        std::vector<IsoXSTable> tables( entries.size() );
        std::vector<std::shared_ptr<const SAB::SABExtended>> sabexts( nc );
        {
          FactoryJobs jobs;
          for ( auto i : ncrange( orig_entries.size() ) ) {
            const auto tdi = orig_entries[i].debyeTemperature;
            IsoXSTable * out = &tables[first_idx[i]];
            if ( !orig_entries[i].shapes.has_value() ) {
              jobs.queue( [out,tdi,temp,mass,thin_reltol]()
              {
                *out = thinIsoXSTable( VDOS::VDOSDebyeXS( tdi, temp, mass )
                                       .createXSTabulation(), thin_reltol );
              } );
              continue;
            }
            //One table per axis, i.e. per split entry:
            const auto shapes = orig_entries[i].shapes.value();
            jobs.queue( [out,tdi,temp,mass,thin_reltol,shapes]()
            {
              const auto ax = createVDOSDebyeAxesXS( tdi, temp, mass,
                                                     shapes.shapes() );
              for ( auto j : ncrange( ax.onePhonon.size() ) ) {
                const std::pair<double,const IsoXSTable*> parts[2]
                  = { { 1.0, &ax.onePhonon[j] }, { 1.0, &ax.multiPhonon } };
                out[j] = thinIsoXSTable( mergeIsoXSTables( parts ),
                                         thin_reltol );
              }
            } );
          }
          //Levels used for all clusters (see lowersLevels):
          const bool lw = GD::lowersLevels( GD::effectiveNumberOfEntries( entries ) );
          auto lower = []( int l ) { return l > 1 ? ncmax( 1, l - 2 ) : l; };
          const int lv = static_cast<int>( vdoslux.lvl() );
          const VDOS::VDOSLux vdoslux_c
            = lw ? vdoslux.reduceLvl( static_cast<unsigned>( lv - lower( lv ) ) )
                 : vdoslux;
          const int knllux_c = lw ? lower( knllux ) : knllux;
          for ( auto ic : ncrange( nc ) ) {
            const auto tdc = td[ic];
            std::shared_ptr<const SAB::SABExtended> * out = &sabexts[ic];
            jobs.queue( [out,tdc,temp,mass,vdoslux_c,knllux_c]()
            {
              auto sabdata
                = extractSABDataFromVDOSDebyeModel( tdc, temp, SigmaBound{ 1.0 },
                                                    mass, vdoslux_c.expansionLux() );
              *out = SAB::createSABExtendedWithCache
                ( knllux_c, std::move( sabdata ),
                  debyeEffectiveTemperature( tdc, temp ), nullptr,
                  SAB::SABExtended::SupportXS::NO );
            } );
          }
          jobs.waitAll();
        }

        //Cluster tables (summed and thinned again), and their sum. With a
        //single cluster, its table is the total:
        std::vector<VDOSDebyeGroupData::Cluster> cls;
        cls.reserve( nc );
        std::vector<IsoXSTable> ctables;
        ctables.reserve( nc );
        for ( auto ic : ncrange( nc ) ) {
          std::vector<std::pair<double,const IsoXSTable*>> parts;
          for ( auto i : clusters[ic] )
            parts.emplace_back( entries[i].scale, &tables[i] );
          ctables.push_back( thinIsoXSTable( mergeIsoXSTables( parts ),
                                             thin_reltol ) );
        }
        tables.clear();
        IsoXSTable total;
        if ( nc == 1 ) {
          total = std::move( ctables.front() );
        } else {
          std::vector<std::pair<double,const IsoXSTable*>> parts;
          for ( auto& t : ctables )
            parts.emplace_back( 1.0, &t );
          total = mergeIsoXSTables( parts );
        }
        for ( auto ic : ncrange( nc ) ) {
          Optional<IsoXSEvaluator> xs;
          if ( nc > 1 )
            xs.emplace( std::move( ctables[ic] ) );
          cls.push_back( { clusters[ic].size(), wc[ic], td[ic], std::move( xs ),
                           std::move( sabexts[ic] ) } );
        }
        PairDD tdrange{ kInfinity, -kInfinity };
        for ( auto& e : entries ) {
          tdrange.first = ncmin( tdrange.first, e.debyeTemperature.dbl() );
          tdrange.second = ncmax( tdrange.second, e.debyeTemperature.dbl() );
        }
        return makeSO<VDOSDebyeGroupData>( temp, mass, orig_entries.size(),
                                           tdrange,
                                           std::move( total ),
                                           std::move( cls ) );
      }

      class VDGFactory final
        : public CachedFactoryBase<VDGKey,VDOSDebyeGroupData,10> {
      public:
        const char* factoryName() const final { return "VDOSDebyeGroupFactory"; }
        std::string keyToString( const VDGKey& key ) const final
        {
          std::ostringstream ss;
          ss << "(vdoslux=" << std::get<0>( key )
             << ";knllux=" << std::get<1>( key )
             << ";T=" << std::get<2>( key ) << "K"
             << ";M=" << std::get<3>( key ) << "u"
             << ";nentries=" << std::get<4>( key ).size() << ")";
          return ss.str();
        }
      protected:
        ShPtr actualCreate( const VDGKey& key ) const final
        {
          return createNoCache( key );
        }
      };
    }
  }
}

std::vector<std::vector<std::size_t>>
NCDI::VDOSDebyeGroupData::clusterEntries( const VecEntries& entries,
                                          Temperature temp, AtomMass mass,
                                          double tolerance )
{
  validateEntries( entries, temp, mass );
  if ( !( tolerance >= 0.0 && std::isfinite( tolerance ) ) )
    NCRYSTAL_THROW2( BadInput, "VDOSDebyeGroupData::clusterEntries: invalid"
                     " tolerance: "
                     << tolerance );
  //Points sorted by (x, input order):
  std::vector<Pt> pts;
  pts.reserve( entries.size() );
  for ( auto i : ncrange( entries.size() ) )
    pts.push_back( { i, entries[i].scale,
                     std::log( debyeIsotropicMSD( entries[i].debyeTemperature,
                                                  temp, mass ) ) } );
  std::stable_sort( pts.begin(), pts.end(),
                    []( const Pt& a, const Pt& b ) { return a.x < b.x; } );
  //Cumulative sums of w, w*x, w*x^2 (x relative to the first, for
  //precision), giving the sse of any range [b,e) in O(1):
  const std::size_t n = pts.size();
  VectD cW( n + 1, 0.0 ), cWx( n + 1, 0.0 ), cWxx( n + 1, 0.0 );
  {
    StableSum sW, sWx, sWxx;
    for ( auto i : ncrange( n ) ) {
      const double w = pts[i].w, x = pts[i].x - pts.front().x;
      sW.add( w );
      sWx.add( w * x );
      sWxx.add( w * x * x );
      cW[i+1] = sW.sum();
      cWx[i+1] = sWx.sum();
      cWxx[i+1] = sWxx.sum();
    }
  }
  auto sse = [&cW,&cWx,&cWxx]( std::size_t b, std::size_t e )
  {
    const double wx = cWx[e] - cWx[b];
    return ncmax( 0.0, ( cWxx[e] - cWxx[b] ) - wx * wx / ( cW[e] - cW[b] ) );
  };
  //Possible range ends (no cuts between identical x values):
  std::vector<std::size_t> ends;
  for ( auto i : ncrange( std::size_t(1), n + 1 ) )
    if ( i == n || pts[i].x > pts[i-1].x )
      ends.push_back( i );
  //Dynamic programming over k=1,2,..: cost[j] is the lowest sse of [0,ends[j])
  //split into k ranges, and from[k-1][j] the start of the last of them (ties:
  //first found). Stop when the full range is within the limit, or no longer
  //improves:
  const double limit = tolerance * tolerance * cW[n];
  const std::size_t m = ends.size();
  VectD cost( m );
  for ( auto j : ncrange( m ) )
    cost[j] = sse( 0, ends[j] );
  std::vector<std::vector<std::size_t>> from;
  from.emplace_back( m, 0 );
  while ( cost.back() > limit && from.size() < m ) {
    const std::size_t k = from.size();//ranges so far
    VectD cnew( m, kInfinity );
    std::vector<std::size_t> fnew( m, 0 );
    for ( auto j : ncrange( k, m ) ) {
      for ( auto i : ncrange( k - 1, j ) ) {
        const double c = cost[i] + sse( ends[i], ends[j] );
        if ( c < cnew[j] ) {
          cnew[j] = c;
          fnew[j] = ends[i];
        }
      }
    }
    if ( !( cnew.back() < cost.back() ) )
      break;
    cost.swap( cnew );
    from.push_back( std::move( fnew ) );
  }
  //Ranges, from the back:
  std::vector<std::pair<std::size_t,std::size_t>> rngs;
  {
    std::size_t e = n;
    for ( auto k = from.size(); k > 0; --k ) {
      const std::size_t je = std::lower_bound( ends.begin(), ends.end(), e )
        - ends.begin();
      nc_assert( je < m && ends[je] == e );
      const std::size_t b = ( k == 1 ? 0 : from[k-1][je] );
      rngs.emplace_back( b, e );
      e = b;
    }
    nc_assert( e == 0 );
  }
  //Decreasing weight (summed directly, so equal weights compare equal; ties:
  //lowest x first):
  std::vector<std::pair<double,std::pair<std::size_t,std::size_t>>> wr;
  for ( auto& r : rngs ) {
    StableSum w;
    for ( auto i : ncrange( r.first, r.second ) )
      w.add( pts[i].w );
    wr.emplace_back( w.sum(), r );
  }
  std::sort( wr.begin(), wr.end(),
             []( const std::pair<double,std::pair<std::size_t,std::size_t>>& a,
                 const std::pair<double,std::pair<std::size_t,std::size_t>>& b )
             {
               return a.first > b.first
                 || ( a.first == b.first && a.second.first < b.second.first );
             } );
  for ( auto i : ncrange( wr.size() ) )
    rngs[i] = wr[i].second;
  std::vector<std::vector<std::size_t>> res;
  res.reserve( rngs.size() );
  for ( auto& r : rngs ) {
    res.emplace_back();
    for ( auto i : ncrange( r.first, r.second ) )
      res.back().push_back( pts[i].idx );
  }
  return res;
}

NCDI::VDOSDebyeGroupData::VDOSDebyeGroupData( Temperature temp, AtomMass mass,
                                              std::size_t nentries,
                                              PairDD tdrange, IsoXSTable xs,
                                              std::vector<Cluster> clusters,
                                              std::unique_ptr<const PartsSampling> parts )
  : m_temp( temp ), m_mass( mass ), m_n( nentries ), m_tdrange( tdrange ),
    m_xs( std::move( xs ) ), m_clusters( std::move( clusters ) ),
    m_parts( std::move( parts ) )
{
#ifndef NDEBUG
  if ( m_parts ) {
    nc_assert_always( m_parts->nParts == m_clusters.size() + 1
                      + m_parts->onePhonon.size() );
    nc_assert_always( m_parts->onePhononXS.size() == m_parts->onePhonon.size() );
    nc_assert_always( m_parts->cumulBound.size()
                      == ( kPartsNE - 1 ) * m_parts->nParts );
    for ( auto& c : m_clusters )
      nc_assert_always( c.xs.has_value() );
    for ( auto& c : m_parts->multiPhononClusters )
      nc_assert_always( c.xs.has_value() );
  } else {
    nc_assert_always( !m_clusters.empty() );
    for ( auto& c : m_clusters )
      nc_assert_always( c.xs.has_value() == ( m_clusters.size() > 1 ) );
  }
#endif
}

NCDI::VDOSDebyeGroupData::VecEntries
NCDI::VDOSDebyeGroupData::splitEntries( const VecEntries& entries,
                                        Temperature temp, AtomMass mass )
{
  VecEntries res;
  res.reserve( entries.size() );
  for ( auto& e : entries ) {
    if ( !e.shapes.has_value() ) {
      res.push_back( e );
      continue;
    }
    for ( auto& a : createDebyeAxes( e.debyeTemperature, temp, mass,
                                     e.shapes.value().shapes() ) )
      res.push_back( { e.scale * a.weight, a.debyeTemperature } );
  }
  return res;
}

NC::ScatterOutcomeIsotropic
NCDI::VDOSDebyeGroupData::sampleScatter( RNG& rng, NeutronEnergy ekin ) const
{
  if ( m_parts ) {
    const auto& ps = *m_parts;
    const double e = ekin.dbl();
    const std::size_t nci = m_clusters.size();
    auto partXS = [&ps,nci,e,this]( std::size_t ip )
    {
      if ( ip < nci )
        return m_clusters[ip].xs.value().eval( e );
      if ( ip == nci )
        return ps.multiPhononXS.value().eval( e );
      return ps.onePhononXS[ip - nci - 1].eval( e );
    };
    std::size_t ip;
    const double u = ( std::log( e ) - kPartsLogE0 ) / partsDLogE();
    if ( u >= 0.0 && u < static_cast<double>( kPartsNE - 1 ) ) {
      //By rejection from the bounds of the cell:
      const double * row = ps.cumulBound.data()
        + static_cast<std::size_t>( u ) * ps.nParts;
      while ( true ) {
        const double r = rng.generate() * row[ps.nParts - 1];
        ip = ncmin( fastUpperBoundIdx( row, ps.nParts, r ), ps.nParts - 1 );
        const double bound = row[ip] - ( ip ? row[ip - 1] : 0.0 );
        nc_assert( partXS( ip ) <= bound );
        if ( rng.generate() * bound < partXS( ip ) )
          break;
      }
    } else {
      //Outside the grid, from all cross sections:
      double r = rng.generate() * m_xs.eval( e );
      for ( ip = 0; ip + 1 < ps.nParts; ++ip )
        if ( ( r -= ncmax( 0.0, partXS( ip ) ) ) < 0.0 )
          break;
    }
    if ( ip < nci )
      return m_clusters[ip].sabext->sampleScatter( rng, ekin );
    if ( ip > nci )
      return ps.onePhonon[ip - nci - 1].sampleScatter( rng, ekin );
    //Multi-phonon block: a cluster by its cross section:
    const auto& mc = ps.multiPhononClusters;
    StableSum s;
    for ( auto& c : mc )
      s.add( c.xs.value().eval( e ) );
    double r = rng.generate() * s.sum();
    for ( std::size_t ic = 0; ic + 1 < mc.size(); ++ic )
      if ( ( r -= mc[ic].xs.value().eval( e ) ) < 0.0 )
        return mc[ic].sabext->sampleScatter( rng, ekin );
    return mc.back().sabext->sampleScatter( rng, ekin );
  }
  if ( m_clusters.size() == 1 )
    return m_clusters.front().sabext->sampleScatter( rng, ekin );
  //Walk through the clusters (largest first), subtracting their cross
  //sections from a random fraction of the total:
  const double e = ekin.dbl();
  double r = rng.generate() * m_xs.eval( e );
  const auto itE = std::prev( m_clusters.end() );
  auto it = m_clusters.begin();
  for ( ; it != itE; ++it ) {
    r -= it->xs.value().eval( e );
    if ( r < 0.0 )
      break;
  }
  return it->sabext->sampleScatter( rng, ekin );
}

NC::shared_obj<const NCDI::VDOSDebyeGroupData>
NCDI::createVDOSDebyeGroupData( std::vector<DebyeTempAndScale> entries,
                                Temperature temp, AtomMass mass,
                                VDOS::VDOSLux vdoslux, int knllux )
{
  validateEntries( entries, temp, mass );
  if ( !vdoslux.allowGrouping() || knllux == -1 )
    NCRYSTAL_THROW2( BadInput, "VDOSDebyeGroupData: not supported for vdoslux="
                     << vdoslux.raw() << " and knllux=" << knllux );
  //Canonical key: sorted entries, scales normalised:
  //(sorting indices, since sorting the entries themselves triggers a false
  //-Wmaybe-uninitialized from GCC 12-13 when moving the Optional shapes)
  std::vector<VDGKeyEntry> u, v;
  u.reserve( entries.size() );
  for ( auto& e : entries )
    u.push_back( { e.debyeTemperature.dbl(), e.scale, e.shapes } );
  std::vector<std::size_t> idx;
  idx.reserve( u.size() );
  for ( auto i : ncrange( u.size() ) )
    idx.push_back( i );
  std::stable_sort( idx.begin(), idx.end(),
                    [&u]( std::size_t a, std::size_t b )
                    { return vectAt( u, a ) < vectAt( u, b ); } );
  v.reserve( u.size() );
  for ( auto i : idx )
    v.push_back( std::move( vectAt( u, i ) ) );
  StableSum stot;
  for ( auto& e : v )
    stot.add( e.scale );
  const double inv = 1.0 / stot.sum();
  for ( auto& e : v )
    e.scale *= inv;
  static VDGFactory s_fact;
  return s_fact.create( VDGKey{ vdoslux.raw(), knllux, temp.dbl(), mass.dbl(),
                                std::move( v ) } );
}
