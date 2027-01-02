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

//Absorption with energy dependent atom data, and the effective temperatures
//which it is based on.

#include "NCrystal/NCrystal.hh"
#include "NCrystal/factories/NCFactImpl.hh"
#include "NCrystal/internal/absorb/NCAbsOOV.hh"
#include "NCrystal/internal/absorb/NCAbsTabulated.hh"
#include "NCrystal/internal/absorb/NCAbsUtils.hh"
#include "NCrystal/internal/atomdb/NCAtomCurves.hh"
#include "NCrystal/internal/infobld/NCInfoBuilder.hh"
#include "NCrystal/internal/utils/NCIsoXSUtils.hh"
#include "NCrystal/internal/vdos/NCVDOSEval.hh"
#include <atomic>
#include <iostream>
namespace NC = NCrystal;
namespace NCF = NCrystal::FactImpl;

#define REQUIRE(x) nc_assert_always(x)

namespace {

  const NC::VectD& energies()
  {
    static const NC::VectD v = NC::logspace( -5.0, 7.0, 3001 );
    return v;
  }

  double evalCurve( const NC::CubicCurve& f, double x )
  {
    x = NC::ncclamp( x, f.x.front(), f.x.back() );
    auto it = std::upper_bound( std::next( f.x.begin() ),
                                std::prev( f.x.end() ), x );
    const std::size_t i = std::distance( f.x.begin(), it )-1;
    const double u = ( x-f.x[i] )/( f.x[i+1]-f.x[i] );
    const double * c = &f.c[4*i];
    return c[0] + u*( c[1] + u*( c[2] + u*c[3] ) );
  }

  double evalXS( const NC::ProcImpl::Process& p, double ekin )
  {
    NC::CachePtr dummy;
    return p.crossSectionIsotropic( dummy, NC::NeutronEnergy{ ekin } ).dbl();
  }

  NC::ProcImpl::ProcPtr createAbs( const std::string& cfg )
  {
    return NC::createAbsorption( cfg ).underlyingPtr();
  }

  double maxRelDiff( const NC::ProcImpl::Process& a,
                     const NC::ProcImpl::Process& b )
  {
    double res = 0.0;
    for ( auto& e : energies() ) {
      const double xa = evalXS( a, e );
      res = NC::ncmax( res, NC::ncabs( evalXS( b, e ) - xa ) / xa );
    }
    return res;
  }

  //The sum over the atoms of their curves:
  void testSumOfAtoms( const std::string& cfg )
  {
    auto info = NC::createInfo( cfg );
    auto abs = createAbs( cfg );
    std::vector<std::pair<double,NC::AtomCurves::CurvePtr>> curves;
    for ( auto& di : info->getDynamicInfoList() )
      curves.emplace_back( di->fraction(),
                           NC::AtomCurves::captureXSTimesSqrtE
                           ( di->atomData().createEnergyDependencyData
                             ( di->effectiveTemperature() ) ) );
    for ( auto& e : energies() ) {
      double expected = 0.0;
      for ( auto& c : curves )
        expected += c.first * evalCurve( c.second, e ) / std::sqrt( e );
      REQUIRE( NC::floateq( evalXS( abs, e ), expected, 1e-13, 0.0 ) );
    }
    REQUIRE( std::isinf( evalXS( abs, 0.0 ) ) );
    const double e0 = NC::const_ekin_2200m_s.dbl();
    std::cout << cfg << ": " << abs->name() << ", relative to 1/v at 1meV: "
              << NC::fmt( evalXS( abs, 1e-3 ) * std::sqrt( 1e-3 / e0 )
                          / info->getXSectAbsorption().dbl(), "%.4f" )
              << ", 2200m/s: "
              << NC::fmt( evalXS( abs, e0 )
                          / info->getXSectAbsorption().dbl(), "%.4f" )
              << ", 1eV: "
              << NC::fmt( evalXS( abs, 1.0 ) * std::sqrt( 1.0 / e0 )
                          / info->getXSectAbsorption().dbl(), "%.4f" )
              << std::endl;
  }

  void testConstant()
  {
    for ( std::string cfg : { "Ag_sg225.ncmat", "solid::Gd2O3/7.41gcm3",
                              "Al_sg225.ncmat;temp=600" } ) {
      cfg += ";atomdb=constant";
      auto info = NC::createInfo( cfg );
      REQUIRE( !NC::AbsUtils::createAbsorptionTable( info ).has_value() );
      auto abs = createAbs( cfg );
      REQUIRE( std::string( abs->name() ) == "AbsOOV" );
      NC::AbsOOV ref( info->getXSectAbsorption() );
      for ( auto& e : energies() )
        REQUIRE( evalXS( abs, e ) == evalXS( ref, e ) );
    }
    std::cout << "Keyword constant OK" << std::endl;
  }

  void testNoDynamicInfo()
  {
    auto create = []( NC::Optional<NC::Temperature> temp )
    {
      NC::InfoBuilder::SinglePhaseBuilder b;
      b.dataSourceName = "manual";
      b.composition
        = NC::createInfo( "solid::Cd/8.65gcm3" )->getComposition();
      b.density = NC::Density{ 8.65 };
      b.temperature = temp;
      return NC::InfoBuilder::buildInfo( std::move( b ) );
    };
    auto eval = []( const NC::Info& info )
    {
      auto t = NC::AbsUtils::createAbsorptionTable( info );
      REQUIRE( t.has_value() );
      return NC::IsoXSEvaluator::oneShotEval( t.value(), 0.17 );
    };
    const double ref = eval( create( NC::Temperature{ 293.15 } ) );
    REQUIRE( eval( create( NC::NullOpt ) ) == ref );
    REQUIRE( eval( create( NC::Temperature{ 20.0 } ) ) != ref );
    std::cout << "Info without dynamic info OK" << std::endl;
  }

  void testMerge()
  {
    //With a 1/v process, in both directions:
    auto ag = createAbs( "Ag_sg225.ncmat" );
    auto oov = NC::makeSO<NC::AbsOOV>( NC::SigmaAbsorption{ 3.0 } );
    REQUIRE( oov->createMerged( *ag, 1.0, 1.0 ) == nullptr );
    for ( bool oov_first : { true, false } ) {
      NC::ProcImpl::ProcComposition::ComponentList l;
      if ( oov_first )
        l.emplace_back( 0.2, oov );
      l.emplace_back( 0.7, ag );
      if ( !oov_first )
        l.emplace_back( 0.2, oov );
      auto p = NC::ProcImpl::ProcComposition
        ::consumeAndCombine( std::move( l ), NC::ProcessType::Absorption );
      REQUIRE( std::string( p->name() ) == "AbsTabulated" );
      for ( auto& e : energies() )
        REQUIRE( NC::floateq( evalXS( p, e ),
                              0.2 * evalXS( oov, e ) + 0.7 * evalXS( ag, e ),
                              1e-14, 0.0 ) );
    }
    std::cout << "Merging OK" << std::endl;
  }

  std::string fileData( const std::string& name )
  {
    std::string res;
    for ( auto& l : *NCF::createTextData( NC::TextDataPath( name ) ) )
      res += l + "\n";
    return res;
  }

  const char * const mp_cfg = "phases<0.85*stdlib::Al_sg225.ncmat"
    "&0.1*stdlib::Ti_sg194.ncmat;atomdb=constant&0.05*stdlib::Ag_sg225.ncmat>";
  const char * const mp_cfg_reordered = "phases<0.05*stdlib::Ag_sg225.ncmat"
    "&0.85*stdlib::Al_sg225.ncmat&0.1*stdlib::Ti_sg194.ncmat;atomdb=constant>";

  void testPhases()
  {
    NC::registerInMemoryFileData
      ( "mp.ncmat", fileData( "stdlib::Al_sg225.ncmat" )
        + "@OTHERPHASES\n  0.1 stdlib::Ti_sg194.ncmat;atomdb=constant\n"
        "  0.05 stdlib::Ag_sg225.ncmat\n" );
    REQUIRE( NC::createInfo( "mp.ncmat" )->isMultiPhase() );
    auto abs1 = createAbs( mp_cfg );
    auto abs2 = createAbs( mp_cfg_reordered );
    auto abs3 = createAbs( "mp.ncmat" );
    for ( auto& p : { abs1, abs2, abs3 } )
      REQUIRE( std::string( p->name() ) == "AbsTabulated" );
    REQUIRE( maxRelDiff( *abs1, *abs2 ) < 1e-13 );
    REQUIRE( maxRelDiff( *abs1, *abs3 ) < 1e-13 );
    //Sum of phases:
    auto info = NC::createInfo( "mp.ncmat" );
    const char * const phases[] = { "stdlib::Al_sg225.ncmat",
                                    "stdlib::Ti_sg194.ncmat;atomdb=constant",
                                    "stdlib::Ag_sg225.ncmat" };
    NC::VectD scale;
    std::vector<NC::ProcImpl::ProcPtr> procs;
    for ( auto& ph : info->getPhases() ) {
      procs.push_back( createAbs( phases[ scale.size() ] ) );
      scale.push_back( ph.first * ph.second->getNumberDensity().dbl()
                       / info->getNumberDensity().dbl() );
    }
    for ( auto& e : energies() ) {
      double expected = 0.0;
      for ( auto i : NC::ncrange( scale.size() ) )
        expected += scale[i] * evalXS( procs[i], e );
      REQUIRE( NC::floateq( evalXS( abs3, e ), expected, 1e-13, 0.0 ) );
    }
    //The factory for single-phase materials can not be requested for it:
    try {
      createAbs( "mp.ncmat;absnfactory=stdabs" );
      REQUIRE( false );
    } catch ( NC::Error::BadInput& ) {
    }
    std::cout << "Phases OK" << std::endl;
  }

  //Like a plugin for a particular material, which only knows about
  //single-phase materials:
  std::atomic<int> s_nproduced( 0 );
  constexpr double single_phase_sigma = 100.0;
  class SinglePhaseFactory final : public NCF::AbsorptionFactory {
  public:
    const char * name() const noexcept override { return "singlephase"; }
    Priority query( const NCF::AbsorptionRequest& r ) const override
    {
      REQUIRE( r.info().isSinglePhase() );
      return ( r.info().getComposition().front().atom.data().elementName()
               == "Ag" ? Priority{ 200 } : Priority{ Priority::Unable } );
    }
    NC::ProcImpl::ProcPtr
    produce( const NCF::AbsorptionRequest& ) const override
    {
      ++s_nproduced;
      return NC::makeSO<NC::AbsOOV>( NC::SigmaAbsorption
                                     { single_phase_sigma } );
    }
  };

  void testSinglePhaseFactory()
  {
    NCF::registerFactory( NC::ncmake_unique<SinglePhaseFactory>() );
    NC::ProcImpl::OptionalProcPtr first;
    for ( std::string cfg : { mp_cfg, mp_cfg_reordered, "mp.ncmat" } ) {
      NC::clearCaches();
      s_nproduced = 0;
      auto abs = createAbs( cfg );
      REQUIRE( s_nproduced == 1 );
      if ( first == nullptr ) {
        first = abs;
        auto info = NC::createInfo( cfg );
        auto& ag = info->getPhases().back();
        const double e0 = NC::const_ekin_2200m_s.dbl();
        const double f_ag = ( ag.first * ag.second->getNumberDensity().dbl()
                              / info->getNumberDensity().dbl() );
        const double expected
          = ( info->getXSectAbsorption().dbl()
              + f_ag * ( single_phase_sigma
                         - ag.second->getXSectAbsorption().dbl() ) );
        REQUIRE( NC::floateq( evalXS( abs, e0 ), expected, 1e-4, 0.0 ) );
      }
      REQUIRE( maxRelDiff( *first, *abs ) < 1e-13 );
    }
    std::cout << "Factory for a single phase OK" << std::endl;
  }

  //Effective temperature of the Debye model by direct integration:
  double debyeTeff( double tdebye, double temp )
  {
    //T_eff = (3/2)*TD*integral_0^1 { x^3*coth(x*TD/(2*T)) }dx
    constexpr int n = 20000;
    NC::StableSum sum;
    for ( auto i : NC::ncrange( n ) ) {
      const double x = ( i + 0.5 ) / n;
      sum.add( x * x * x / std::tanh( 0.5 * x * tdebye / temp ) );
    }
    return 1.5 * tdebye * sum.sum() / n;
  }

  void testEffectiveTemperature()
  {
    for ( bool aniso : { false, true } )
      NC::registerInMemoryFileData
        ( aniso ? "debye_aniso.ncmat" : "debye.ncmat",
          std::string( "NCMAT v8\n"
                       "@CELL\n  lengths 3 3 3.1\n  angles 90 90 90\n"
                       "@SPACEGROUP\n  123\n"
                       "@ATOMSITES\n  Al 0 0 0" )
          + ( aniso ? " uij 1 1 3 0 0 0" : "" )
          + "\n@DYNINFO\n  element Al\n  fraction 1\n  type vdosdebye\n"
          "  debye_temp 400\n" );
    auto h2o = fileData( "stdlib::LiquidWaterH2O_T293.6K.ncmat" );
    auto i = h2o.find( "scatknl\n" );
    REQUIRE( i != std::string::npos );
    h2o.insert( i + 8, "  effective_temperature 600\n" );
    h2o = "NCMAT v8" + h2o.substr( h2o.find( '\n' ) );
    NC::registerInMemoryFileData( "h2o.ncmat", std::move( h2o ) );

    for ( std::string cfg : { "Al_sg225.ncmat", "Al_sg225.ncmat;temp=20",
                              "debye.ncmat", "debye.ncmat;temp=20",
                              "debye_aniso.ncmat", "debye_aniso.ncmat;temp=20",
                              "gasmix::Ar", "LiquidWaterH2O_T293.6K.ncmat",
                              "h2o.ncmat", "void.ncmat",
                              "Al_sg225.ncmat;temp=1e6" } ) {
      std::cout << cfg << ":";
      for ( auto& di : NC::createInfo( cfg )->getDynamicInfoList() ) {
        const double teff = di->effectiveTemperature().dbl();
        const double temp = di->temperature().dbl();
        REQUIRE( teff >= temp );
        if ( auto di_vdos = dynamic_cast<const NC::DI_VDOS*>( di.get() ) )
          if ( temp < 1e6 )
            REQUIRE( teff == NC::VDOS::VDOSEval( di_vdos->vdosData() )
                     .calcEffectiveTemperature() );
        if ( cfg.rfind( "debye.", 0 ) == 0 )
          REQUIRE( NC::floateq( teff, debyeTeff( 400.0, temp ), 1e-6, 0.0 ) );
        std::cout << " T_eff(" << di->atomData().description( false ) << ")="
                  << NC::fmt( teff, "%.6g" ) << "K"
                  << ( teff == temp ? " (temperature)" : "" );
      }
      std::cout << std::endl;
    }
  }

}

int main()
{
  for ( auto temp : { "20", "293.15", "1000" } )
    for ( std::string cfg : { "stdlib::Al_sg225.ncmat",
                              "stdlib::Ag_sg225.ncmat",
                              "solid::Cd/8.65gcm3", "solid::Gd2O3/7.41gcm3" } )
      testSumOfAtoms( cfg + ";temp=" + temp );
  for ( auto cfg : { "stdlib::LiquidWaterH2O_T293.6K.ncmat",
                     "gasmix::Kr", "gasmix::Kr/1000K" } )
    testSumOfAtoms( cfg );
  testConstant();
  testNoDynamicInfo();
  testMerge();
  testPhases();
  testEffectiveTemperature();
  testSinglePhaseFactory();//last, as it registers a factory
  std::cout << "Tests completed" << std::endl;
  return 0;
}
