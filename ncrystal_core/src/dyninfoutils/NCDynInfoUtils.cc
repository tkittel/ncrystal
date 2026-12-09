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

#include "NCrystal/internal/dyninfoutils/NCDynInfoUtils.hh"
#include "NCrystal/internal/dyninfoutils/NCVDOSDebyeAniso.hh"
#include "NCrystal/internal/phys_utils/NCDebyeMSD.hh"
#include "NCrystal/internal/vdos/NCVDOSCache.hh"
#include "NCrystal/internal/fact_utils/NCFactoryUtils.hh"
#include "NCrystal/internal/utils/NCMath.hh"
#include "NCrystal/internal/vdos/NCVDOSToScatKnl.hh"
#include "NCrystal/internal/sab/NCSABUtils.hh"
#include "NCrystal/internal/vdos/NCVDOSEval.hh"
#include "NCrystal/internal/extd_utils/NCSABAnalyser.hh"
namespace NC = NCrystal;
namespace NCDI = NCrystal::DynInfoUtils;

namespace NCRYSTAL_NAMESPACE {

  namespace DICache {

    namespace {

      using VDOSLux = VDOS::VDOSLux;

      inline VDOSLux vdoslux_reduced_for_debye( const VDOSLux& v )
      {
        //Legacy reduces 3 levels, but this was too confusing and erratic and
        //was abandoned for nextgen.
        return v.reduceLvl( v.isLegacy() ? 3u : 0u );
      }

      using VDOSDebyeKey
      = std::tuple<VDOSLux,uint64_t,uint64_t,uint64_t,uint64_t>;

      //For VDOS Debye we can easily share work between different Info objects
      //or phases, since the number of dependent parameters is very low. Thus,
      //we base the key on the rounded values of those parameters, and make sure
      //we only base calculations on values derived from those rounded values:
      struct VDOSDebyePars {
        VDOSLux vdoslux;
        AtomMass elementMass;
        Temperature temperature;
        DebyeTemperature debyeTemperature;
        SigmaBound boundXS;
      };

      VDOSDebyeKey getDebyeKey( VDOSLux vdoslux_orig,
                                Temperature t,
                                DebyeTemperature dt,
                                SigmaBound sb,
                                AtomMass mass ) {
        dt.validate();
        t.validate();
        sb.validate();
        mass.validate();
        nc_assert( sb.get() > 0.0 && sb.get() < 1.0e6 );
        nc_assert( dt.get() > 0.0 && dt.get() < 1.0e5 );
        nc_assert( mass.get() > 0.0 && mass.get() < 1.0e5 );
        auto roundFct = [](double x)
        {
          nc_assert_always(x>0.0&&x<1.0e11);
          return static_cast<uint64_t>(1e7*x+0.5);
        };
        const auto vdoslux = vdoslux_reduced_for_debye(vdoslux_orig);
        return VDOSDebyeKey( vdoslux,
                             roundFct(mass.get()),
                             //sb might be zero in rare corner cases:
                             (sb.get()?roundFct(sb.get()):uint64_t(0)),
                             roundFct(t.get()),
                             roundFct(dt.get()) );
      }

      VDOSDebyeKey getDebyeKey(VDOSLux vdoslux, const DI_VDOSDebye& di) {
        return getDebyeKey(vdoslux,
                           di.temperature(),
                           di.debyeTemperature(),
                           di.atomData().scatteringXS(),
                           di.atomData().averageMassAMU());
      }

      VDOSDebyePars debyekey2params( const VDOSDebyeKey& key ) {
        //always base calculations only on what can be extracted using the key
        //(this is important due to rounding):
        //NB: Divide by 1e7 rather than multiply by 1e-7, so that e.g. T=0.1K
        //round-trips exactly (0.1 is the lowest supported temperature, and
        //1000000*1e-7 is 0.09999999999999999):
        return { std::get<0>(key),
                 AtomMass{std::get<1>(key)/1e7},
                 Temperature{std::get<3>(key)/1e7},
                 DebyeTemperature{std::get<4>(key)/1e7},
                 SigmaBound{std::get<2>(key)/1e7} };
      }

      //For regular VDOS expansion, we need a bit more care.
      struct VDOSExpandInput {
        const VDOSData* vdosdata = nullptr;
        Optional<NeutronEnergy> requestedEMax;
        VDOSLux vdoslux;
        VDOS::PhononOrderScaling orderScaling;
        Optional<VDOS::DisplacementShapesPtr> shapes;
      };

      //Anisotropic displacement shapes of the atom of a dyninfo (NullOpt if
      //isotropic or unknown):
      Optional<VDOS::DisplacementShapes> shapesOfDynInfo( const DynamicInfo& di )
      {
        const AtomInfo* ai = di.correspondingAtomInfo();
        if ( !ai )
          return NullOpt;
        return VDOS::extractDisplacementShapes( *ai );
      }

      //Shapes of a VDOSDebye entry for its inelastic scattering at vdoslux
      //(as used for both its kernel and its effective temperature):
      Optional<VDOS::DisplacementShapesPtr>
      inelasticShapesOf( const DI_VDOSDebye& di, VDOSLux vdoslux )
      {
        return VDOS::prepareInelasticShapes( shapesOfDynInfo( di ), vdoslux,
                                             di.debyeTemperature(),
                                             di.temperature(),
                                             di.atomData().averageMassAMU() );
      }

      struct VDOSExpandCacheKey {
        UniqueIDValue uid_vdosdata = {0};
        UniqueIDValue uid_shapes = {0};//0: isotropic
        Optional<NeutronEnergy> requestedEMax;
        VDOS::PhononOrderScaling orderScaling;
        VDOSLux vdoslux;
        bool operator<(const VDOSExpandCacheKey& o ) const
        {
          if ( uid_vdosdata != o.uid_vdosdata )
            return uid_vdosdata < o.uid_vdosdata;
          if ( uid_shapes != o.uid_shapes )
            return uid_shapes < o.uid_shapes;
          if ( requestedEMax != o.requestedEMax )
            return requestedEMax < o.requestedEMax;
          if ( orderScaling != o.orderScaling )
            return orderScaling < o.orderScaling;
          return vdoslux < o.vdoslux;
        }

        void adopt( const VDOSExpandInput& i )
        {
          orderScaling = i.orderScaling;
          vdoslux = i.vdoslux;
          requestedEMax = i.requestedEMax;
          uid_shapes = ( i.shapes.has_value()
                         ? i.shapes.value().getUniqueID()
                         : UniqueIDValue{0} );
        }
      };

      Optional<NeutronEnergy>
      requestedEMaxFromEgrid( const std::shared_ptr<const VectD>& egrid )
      {
        //egrid is either the grid pts directly (when size>3), of the form
        //[emin, emax, npts], where 0 entries (or null ptr) indicates no value.
        if ( !egrid || egrid->empty() )
          return NullOpt;
        nc_assert_always(egrid->size()>=3);
        return NeutronEnergy{ egrid->size()==3 ? egrid->at(1) : egrid->back() };
      }

      shared_obj<const SABData>
      extractFrom_VDOSNoCache( const VDOSExpandInput& input )
      {
        //If user specified an energy-grid with a specific upper energy, Emax,
        //this is essentially a request to expand the vdos out to that energy:
        nc_assert(input.vdosdata);
        const VDOSData& vd = *input.vdosdata;

        SABData sabdata
          = SAB::transformKernelToStdFormat
          ( createScatteringKernel( vd,
                                    input.vdoslux,
                                    input.requestedEMax,
                                    input.orderScaling,
                                    input.shapes ) );
        return std::make_shared<const SABData>(std::move(sabdata));
      }

      using VDOSKeyThin = VDOSExpandCacheKey;
      struct VDOSKeyThick {
        VDOSExpandCacheKey key_thin;
        VDOSExpandInput key_thick;
      };

      struct VDOSKeyThinner {
        using key_type = VDOSKeyThick;
        using thinned_key_type = VDOSKeyThin;
        template <class TMap>
        static typename TMap::mapped_type&
        cacheMapLookup( TMap& map, const key_type& key,
                        Optional<thinned_key_type>& tkey )
        {
          if ( !tkey.has_value() )
            tkey = key.key_thin;
          return map[tkey.value()];
        }
      };

      class VDOS2SABFactory final
        : public CachedFactoryBase<VDOSKeyThick, SABData,
                                   30/*NStrongRefsKept*/,VDOSKeyThinner> {
      public:
        const char* factoryName() const override { return "VDOS2SABFactory"; }
        std::string keyToString( const VDOSKeyThick& key_thick ) const override
        {
          const auto& k = key_thick.key_thin;
          std::ostringstream ss;
          ss<<"(VDOSData id="<<k.uid_vdosdata.value
            <<";vdoslux="<<k.vdoslux.raw();
          if ( k.uid_shapes.value )
            ss<<";shapes id="<<k.uid_shapes.value;
          if ( k.requestedEMax.has_value() )
            ss<<";requestedEMax="<<k.requestedEMax.value();
          if ( !k.orderScaling.isTrivial() )
            ss<<";orderScaling="<<k.orderScaling.toString();
          ss<<")";
          return ss.str();
        }
      protected:
        ShPtr actualCreate( const VDOSKeyThick& key ) const override
        {
          return extractFrom_VDOSNoCache( key.key_thick );
        }
      };

      shared_obj<const SABData>
      extractFrom_DI_VDOS( const DI_VDOS& di_vdos, bool try_use_cache,
                           const NCDI::KernelOptions& opts )
      {
        VDOSExpandInput input;
        const auto& vd = di_vdos.vdosData();
        input.vdosdata = &vd;
        input.requestedEMax = ( opts.emax.has_value()
                                ? opts.emax
                                : requestedEMaxFromEgrid( di_vdos.energyGrid() ) );
        input.vdoslux = opts.vdoslux.expansionLux();
        input.orderScaling = opts.orderScaling;
        input.shapes = VDOS::prepareInelasticShapes( shapesOfDynInfo( di_vdos ),
                                                     opts.vdoslux, vd );
        const VDOS::DI_VDOSShPtr* di_vdosshptr
          = ( try_use_cache
              ? dynamic_cast<const VDOS::DI_VDOSShPtr*>(&di_vdos) : nullptr );
        if (!di_vdosshptr)
          return extractFrom_VDOSNoCache(input);

        VDOSExpandCacheKey key;
        key.adopt(input);
        key.uid_vdosdata = di_vdosshptr->vdosDataHashPtr().data().getUniqueID();
        VDOSKeyThick cachekey;
        cachekey.key_thin = key;
        cachekey.key_thick = input;
        static VDOS2SABFactory s_vdos2sabfactory;
        return s_vdos2sabfactory.create(cachekey);
      }

      //VDOSDebye cache key with the displacement shapes (only their unique ID
      //is used for lookups) and the remaining kernel options:
      struct VDOSDebyeKeyThick {
        VDOSDebyeKey base;
        Optional<VDOS::DisplacementShapesPtr> shapes;
        VDOS::PhononOrderScaling orderScaling;
        Optional<NeutronEnergy> emax;
      };
      using VDOSDebyeKeyThin = std::tuple<VDOSDebyeKey,std::uint64_t,
                                          VDOS::PhononOrderScaling,
                                          Optional<NeutronEnergy>>;
      struct VDOSDebyeKeyThinner {
        using key_type = VDOSDebyeKeyThick;
        using thinned_key_type = VDOSDebyeKeyThin;
        template <class TMap>
        static typename TMap::mapped_type&
        cacheMapLookup( TMap& map, const key_type& key,
                        Optional<thinned_key_type>& tkey )
        {
          if ( !tkey.has_value() )
            tkey = VDOSDebyeKeyThin( key.base,
                                     ( key.shapes.has_value()
                                       ? key.shapes.value().getUniqueID().value
                                       : 0 ),
                                     key.orderScaling, key.emax );
          return map[tkey.value()];
        }
      };

      shared_obj<const SABData>
      extractFromDIVDOSDebyeNoCache( const VDOSDebyeKeyThick& keythick )
      {
        const auto& key = keythick.base;
        auto param = debyekey2params( key );
        //Setup VDOS data from Debye Model. We only specify points in the upper
        //50% of [0,debye_energy], to benefit from the quadratic scaling below
        //the first grid point implemented in VDOSEval (i.e. we get a more
        //precise G1 function constructed):
        //With anisotropic displacements, the spectrum is the average of the
        //Debye spectra of the principal axes (see NCVDOSDebyeAniso.hh):
        auto vdosdata = ( keythick.shapes.has_value()
                          ? NCDI::createVDOSDebyeAxes
                          ( NCDI::createDebyeAxes
                            ( param.debyeTemperature, param.temperature,
                              param.elementMass,
                              keythick.shapes.value().shapes() ),
                            param.temperature, param.boundXS,
                            param.elementMass )
                          : NCDI::createVDOSDebye( param.debyeTemperature,
                                                   param.temperature,
                                                   param.boundXS,
                                                   param.elementMass ) );
        SABData sabdata = SAB::transformKernelToStdFormat
          ( createScatteringKernel( vdosdata, param.vdoslux, keythick.emax,
                                    keythick.orderScaling, keythick.shapes ) );
        return std::make_shared<const SABData>(std::move(sabdata));
      }

      class VDOSDebye2SABFactory
        : public CachedFactoryBase<VDOSDebyeKeyThick,SABData,10,
                                   VDOSDebyeKeyThinner> {
      public:
        const char* factoryName() const final { return "VDOSDebye2SABFactory"; }
        std::string keyToString( const VDOSDebyeKeyThick& keythick ) const final
        {
          auto p = debyekey2params( keythick.base );
          std::ostringstream ss;
          ss<<"(vdoslux="<<p.vdoslux.raw()
            <<";M="<<p.elementMass
            <<";T="<<p.temperature
            <<";TDebye="<<p.debyeTemperature
            <<";boundXS="<<p.boundXS;
          if ( keythick.shapes.has_value() )
            ss<<";shapes id="<<keythick.shapes.value().getUniqueID().value;
          if ( !keythick.orderScaling.isTrivial() )
            ss<<";orderScaling="<<keythick.orderScaling.toString();
          if ( keythick.emax.has_value() )
            ss<<";emax="<<keythick.emax.value();
          ss<<")";
          return ss.str();
        }
      protected:
        virtual ShPtr actualCreate( const VDOSDebyeKeyThick& key ) const final
        {
          return extractFromDIVDOSDebyeNoCache(key);
        }
      };

      shared_obj<const SABData>
      extractFromDIVDOSDebye( const VDOSDebyeKeyThick& key )
      {
        static VDOSDebye2SABFactory s_vdosdebye2sabfactory;
        return s_vdosdebye2sabfactory.create(key);
      }
    }
  }
}

NC::shared_obj<const NC::SABData>
NCDI::extractSABDataFromVDOSDebyeModel( DebyeTemperature debT,
                                        Temperature temperature,
                                        SigmaBound boundXS,
                                        AtomMass elementMassAMU,
                                        const KernelOptions& opts,
                                        bool useCache,
                                        Optional<VDOS::DisplacementShapesPtr> shapes )
{
  DICache::VDOSDebyeKeyThick key{ DICache::getDebyeKey(opts.vdoslux.expansionLux(),
                                                       temperature,debT,boundXS,
                                                       elementMassAMU),
                                  std::move( shapes ), opts.orderScaling,
                                  opts.emax };
  if (!useCache)
    return DICache::extractFromDIVDOSDebyeNoCache(key);
  return DICache::extractFromDIVDOSDebye(key);
}

NC::shared_obj<const NC::SABData>
NCDI::extractSABDataFromDynInfo( const NC::DI_ScatKnl* di,
                                 const KernelOptions& opts,
                                 bool useCache )
{
  nc_assert( di );

  //==> VDOSDebye
  auto di_vdosdebye = dynamic_cast<const DI_VDOSDebye*>(di);
  if (di_vdosdebye) {
    auto shapes = DICache::inelasticShapesOf( *di_vdosdebye, opts.vdoslux );
    DICache::VDOSDebyeKeyThick key{ DICache::getDebyeKey
                                    ( opts.vdoslux.expansionLux(),
                                      *di_vdosdebye ),
                                    std::move( shapes ), opts.orderScaling,
                                    opts.emax };
    if (!useCache)
      return DICache::extractFromDIVDOSDebyeNoCache(key);
    return DICache::extractFromDIVDOSDebye(key);
  }

  //==> Directly specified kernels:
  auto di_direct = dynamic_cast<const DI_ScatKnlDirect*>(di);
  if (di_direct) {
    if ( !opts.orderScaling.isTrivial() || opts.emax.has_value() )
      NCRYSTAL_THROW(BadInput,"Phonon order scale factors and a maximum"
                     " energy can only be used for kernels expanded from a"
                     " phonon spectrum.");
    return di_direct->ensureBuildThenReturnSAB();
  }

  //==> VDOS:
  auto di_vdos = dynamic_cast<const DI_VDOS*>(di);
  if (di_vdos)
    return DICache::extractFrom_DI_VDOS( *di_vdos, useCache, opts );

  //==> Unknown:
  NCRYSTAL_THROW(LogicError,"Unknown DI_ScatKnl sub class");
  return std::shared_ptr<const SABData>{nullptr};
}

NC::Optional<NC::Temperature>
NCDI::extractTeffFromDynInfo( const DI_ScatKnl* di, VDOS::VDOSLux vdoslux )
{
  if ( auto di_vdebye = dynamic_cast<const DI_VDOSDebye*>( di ) )
    return calcDebyeModelEffectiveTemperature
      ( di_vdebye->debyeTemperature(), di->temperature(),
        di->atomData().averageMassAMU(),
        DICache::inelasticShapesOf( *di_vdebye, vdoslux ) );
  if ( auto di_vdos = dynamic_cast<const DI_VDOS*>( di ) ) {
    //NB: both VDOSEval and the DoValidate constructor here guard the
    //sanity of the value (as does the SCT code itself later):
    return Temperature{ DoValidate,
                        VDOS::VDOSEval( di_vdos->vdosData() )
                        .calcEffectiveTemperature() };
  }
  if ( auto di_direct = dynamic_cast<const DI_ScatKnlDirect*>( di ) ) {
    const auto& teff = di_direct->providedTeffMSD().effectiveTemperature;
    if ( teff.has_value() )
      return Temperature{ DoValidate, teff.value().dbl() };
    return ( SABAnalyser::
             estimateTeffMSD( *di_direct->ensureBuildThenReturnSAB() )
             .effectiveTemperature );
  }
  return NullOpt;
}

NC::Optional<double>
NCDI::extractMSDFromDynInfo( const DI_ScatKnl* di )
{
  if ( auto di_vdos = dynamic_cast<const DI_VDOS*>( di ) )
    return VDOS::VDOSEval( di_vdos->vdosData() ).getMSD();
  if ( auto di_vdebye = dynamic_cast<const DI_VDOSDebye*>( di ) )
    return debyeIsotropicMSD( di_vdebye->debyeTemperature(),
                              di->temperature(),
                              di->atomData().averageMassAMU() );
  if ( auto di_direct = dynamic_cast<const DI_ScatKnlDirect*>( di ) ) {
    const double msd = di_direct->providedTeffMSD().msd;
    if ( msd > 0.0 )
      return msd;
    if ( msd == 0.0 )
      return NullOpt;//unavailable
    return SABAnalyser
      ::estimateTeffMSD( *di_direct->ensureBuildThenReturnSAB() ).msd;
  }
  return NullOpt;
}

NC::Temperature
NCDI::calcDebyeModelEffectiveTemperature
( DebyeTemperature td, Temperature temp, AtomMass mass,
  const Optional<VDOS::DisplacementShapesPtr>& shapes )
{
  if ( !shapes.has_value() )
    return debyeEffectiveTemperature( td, temp );
  return calcDebyeAxesEffectiveTemperature
    ( createDebyeAxes( td, temp, mass, shapes.value().shapes() ), temp );
}

//Idealised VDOS based only on Debye temperature:
NC::Temperature
NCDI::debyeEffectiveTemperature( DebyeTemperature debyeTemperature,
                                 Temperature temperature )
{
  //The scale of the VDOS and the atom mass do not affect the result:
  auto vdos = createVDOSDebye( debyeTemperature, temperature,
                               SigmaBound{ 1.0 }, AtomMass{ 1.0 } );
  return Temperature{ DoValidate,
                      VDOS::VDOSEval( vdos ).calcEffectiveTemperature() };
}

NC::VDOSData NCDI::createVDOSDebye( DebyeTemperature debyeTemperature,
                                    Temperature temperature,
                                    SigmaBound boundXS,
                                    AtomMass elementMassAMU )
{
  //NB: Must keep function exactly synchronised with createVDOSDebye function in
  //Python interface:
  //Grid points (991..1001)*h with h=debye_energy/1000.5: the density is e^2
  //up to debye_energy-h/2 and 0 at debye_energy+h/2. So the parabola below
  //the first point is exact, and the cliff at debye_energy (not representable
  //on a grid) becomes a linear ramp over one bin, centred on debye_energy:
  const double debye_energy = constant_boltzmann*debyeTemperature.get();
  const double h = debye_energy / 1000.5;
  const double scale = 1.0 / (debye_energy*debye_energy);
  VectD vdos_density;
  vdos_density.reserve(11);
  for ( auto i : ncrange( 991, 1001 ) ) {
    const double e = i * h;
    vdos_density.push_back( e*e*scale );
  }
  vdos_density.push_back( 0.0 );
  return VDOSData( PairDD( 991.0*h, 1001.0*h ),
                   std::move(vdos_density),
                   temperature,
                   boundXS,
                   elementMassAMU );
}
