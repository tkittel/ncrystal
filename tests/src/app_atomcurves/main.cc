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

//Energy dependent scattering lengths and cross sections of atoms, against
//values from atomdata_edep/scripts/reference_values.py of the ncrystal-dataprep
//repository.

#include "NCrystal/internal/atomdb/NCAtomCurves.hh"
#include "NCrystal/internal/atomdb/NCAtomDB.hh"
#include "NCrystal/internal/atomdb/NCAtomDBExtender.hh"
#include "NCrystal/internal/atomdb/NCAtomDataBuilder.hh"
#include "NCrystal/internal/utils/NCMath.hh"
#include <iostream>
namespace NC = NCrystal;
namespace NCAC = NCrystal::AtomCurves;
namespace NCADB = NCrystal::AtomDataBuilder;

#define REQUIRE(x) nc_assert_always(x)
#define REQUIREFLTEQ(x,y) nc_assert_always(NC::floateq(x,y))

namespace {

  constexpr NC::Temperature kRoomTemp{ 293.15 };
  constexpr double kE2200 = NC::const_ekin_2200m_s.dbl();
  constexpr double kImPerAbs = 2.780562549e-5;//optical theorem at kE2200

  struct RefVals {
    unsigned Z, A;
    double temp, ekin;//K and eV
    double re, im, inc, abs;//sqrt(barn) and barn
  };

  constexpr RefVals refvals[] = {
    { 1, 0, 293.15, 0.001, -0.3739, 9.24816e-06, 80.26, 1.67291 },
    { 1, 0, 293.15, 1, -0.373903, 9.27015e-06, 80.2603, 0.0529021 },
    { 1, 0, 293.15, 100, -0.374233, 9.24816e-06, 80.2212, 0.00529021 },
    { 2, 3, 293.15, 1, 0.574, 0.148111, 1.59999, 847.235 },
    { 3, 0, 293.15, 1, -0.19, 0.00198501, 0.919988, 11.3548 },
    { 5, 10, 293.15, 1, -0.01, 0.106589, 3, 609.719 },
    { 5, 10, 293.15, 100, -0.01, 0.106097, 3, 60.6905 },
    { 13, 0, 293.15, 0.001, 0.3449, 6.42318e-06, 0.00820003, 1.16189 },
    { 13, 0, 293.15, 10, 0.344817, 6.40923e-06, 0.00817844, 0.0115937 },
    { 13, 0, 293.15, 300, 0.342564, 6.02577e-06, 0.00764714, 0.00199008 },
    { 25, 0, 293.15, 1, -0.37453, 0.000372453, 0.394241, 2.12223 },
    { 25, 0, 293.15, 336, -4.14289, 8.89462, 1612.95, 46.3899 },
    { 26, 0, 293.15, 1, 0.944842, 7.11338e-05, 0.399893, 0.406905 },
    { 26, 0, 293.15, 400, 0.888554, 5.92005e-05, 0.370476, 0.0169322 },
    { 27, 0, 293.15, 1, 0.244278, 0.00104573, 4.82497, 5.98187 },
    { 27, 0, 293.15, 132, 0.0038112, 20.8764, 4394.51, 852.042 },
    { 40, 96, 293.15, 0.001, 0.55, 6.36484e-07, 7.8165e-10, 0.11513 },
    { 40, 96, 293.15, 303.3, 0.545172, 0.177764, 29.1273, 29.926 },
    { 43, 0, 20, 5.6, 1.25679, 2.2685, 62.0197, 5346.02 },
    { 43, 0, 20, 20, -0.134401, 0.338433, 16.2373, 421.507 },
    { 45, 103, 293.15, 0.1, 0.58396, 0.00455359, 0.308436, 82.3703 },
    { 45, 103, 293.15, 1.257, 0.626937, 0.935354, 5.04849, 4756.55 },
    { 48, 0, 20, 0.001, 0.507495, 0.0536577, 2.49848, 9706.19 },
    { 48, 0, 20, 0.178, 0.662714, 0.574463, 38.7938, 7747.79 },
    { 48, 0, 20, 1, 0.706891, 0.00289617, 0.648299, 16.1457 },
    { 48, 0, 20, 89.6, 1.69824, 3.3161, 1243.22, 617.169 },
    { 48, 0, 293.15, 0.001, 0.507119, 0.0538322, 2.5143, 9737.76 },
    { 48, 0, 293.15, 0.178, 0.667767, 0.56223, 38.0912, 7582.71 },
    { 48, 0, 293.15, 1, 0.706889, 0.00289917, 0.648411, 16.1627 },
    { 48, 0, 293.15, 89.6, 0.922351, 1.99934, 794.589, 373.841 },
    { 48, 0, 293.15, 850, 0.55831, 0.0317031, 6.99183, 2.27574 },
    { 48, 113, 293.15, 0.128, -1.541, 2.66273, 30.4703, 42443.4 },
    { 48, 113, 293.15, 0.178, 0.6808, 4.60113, 98.2939, 62048.1 },
    { 49, 0, 600, 1.457, 0.65824, 5.33725, 665.825, 24283.4 },
    { 49, 0, 600, 3, 0.791276, 0.00745471, 0.467051, 19.0001 },
    { 60, 143, 20, 263.7, 0.00553475, 0.000413861, 0.285257, 0.145786 },
    { 60, 144, 293.15, 74.9, 0.00282007, 9.52533e-05, 6.83742e-06, 0.0629588 },
    { 62, 0, 293.15, 0.0976, 0.435393, 0.953728, 135.679, 17355.2 },
    { 62, 0, 293.15, 8.05, 0.922839, 24.3806, 25990.1, 16156.9 },
    { 62, 147, 20, 31.8, -1.50484, 0.368357, 44.2583, 337.349 },
    { 62, 147, 20, 647.9, -0.0934177, 0.107888, 6.50782, 24.2457 },
    { 63, 0, 293.15, 0.01, 0.743085, 0.155954, 2.6842, 8920.32 },
    { 63, 0, 293.15, 0.321, 0.325071, 0.335948, 11.5229, 3386.89 },
    { 63, 0, 293.15, 0.46, 0.770734, 1.36669, 67.3524, 11438.8 },
    { 64, 0, 293.15, 0.001, 0.196286, 1.08352, 129.018, 195998 },
    { 64, 0, 293.15, 0.0314, 0.802484, 1.39132, 148.852, 44912.8 },
    { 64, 0, 293.15, 0.3, 1.03251, 0.0543773, 3.01952, 567.903 },
    { 64, 0, 293.15, 2, 0.760409, 0.056991, 3.35667, 230.52 },
    { 66, 158, 293.15, 82.8, 0.0455268, 0.0321694, 6.94567, 17.805 },
    { 66, 160, 293.15, 8.33, -0.00174135, 0.0120822, 0.00433959, 23.9465 },
    { 72, 177, 293.15, 1.1, 0.0189891, 5.29675, 611.583, 27938.5 },
    { 72, 177, 293.15, 2.38, -1.0845, 14.3035, 3666.74, 46863.4 },
    { 73, 180, 293.15, 0.435, 0.888018, 1.05771, 19.9, 9136.76 },
    { 74, 0, 20, 4.15, 0.389257, 1.80334, 133.329, 4894.29 },
    { 74, 0, 20, 18.8, -5.8237, 24.749, 20793.7, 4081.39 },
    { 77, 0, 293.15, 0.654, 1.01331, 0.731449, 24.7887, 5143.82 },
    { 77, 0, 293.15, 5.36, 0.984102, 2.01476, 262.147, 4669.82 },
    { 78, 190, 293.15, 490, -0.0974855, 0.0455656, 2.8723, 11.7749 },
    { 79, 197, 293.15, 4.89, -0.364133, 11.7155, 1613.56, 26995.2 },
    { 79, 197, 293.15, 5.2, 4.04235, 0.756639, 77.8356, 1618.15 },
    { 79, 197, 293.15, 60.3, 0.971436, 7.85497, 1411.85, 3614.96 },
    { 92, 0, 293.15, 0.3, 0.839727, 0.000238627, 0.00418182, 2.49217 },
    { 92, 0, 293.15, 6.67, 0.544078, 3.40788, 323.309, 7086.39 },
    { 92, 0, 293.15, 36.7, 2.4663, 13.9659, 5495.11, 5235.61 },
    { 92, 0, 293.15, 500, 0.895218, 0.00519826, 0.00607502, 0.149024 },
    { 92, 235, 293.15, 0.3, 1.02453, 0.0224872, 0.201304, 234.851 },
    { 92, 235, 293.15, 8.78, 0.909893, 0.511982, 3.78065, 984.82 },
    { 1, 0, 293.15, 1500, -0.373678, 9.18137e-06, 79.0415, 0.00135187 },
    { 1, 0, 293.15, 30000, -0.343249, 8.43373e-06, 66.6929, 0.000256065 },
    { 1, 0, 293.15, 2e+06, -0.139854, 3.43625e-06, 11.0716, 3.57457e-05 },
    { 1, 0, 293.15, 3e+07, -0.0693667, 1.70436e-06, 2.72373, 1.96321e-05 },
    { 18, 38, 293.15, 1500, 0.509355, 3.00012e-05, 2.08338e-11, 0.00190635 },
    { 18, 38, 293.15, 30000, 0.312176, 1.83873e-05, 7.82576e-12, 1.83275e-05 },
    { 18, 38, 293.15, 2e+06, 0.50883, 2.99703e-05, 2.07909e-11, 0.00110666 },
    { 18, 38, 293.15, 3e+07, 0.247688, 1.45889e-05, 4.92647e-12, 0.0763925 },
    { 21, 0, 293.15, 1500, 0.381982, 0.000477298, 0.00975598, 0.0165496 },
    { 21, 0, 293.15, 30000, 0.92999, 0.00116205, 0.0578286, 0.0619886 },
    { 21, 0, 293.15, 2e+06, 0.442403, 0.000552797, 0.0130865, 0.0269027 },
    { 21, 0, 293.15, 3e+07, 0.249961, 0.000312334, 0.00417763, 0.099884 },
    { 22, 49, 293.15, 1500, 0.0224262, 0.000685701, 3.97116, 0.00436271 },
    { 22, 49, 293.15, 30000, 0.0782876, 0.00239371, 48.3941, 0.0306381 },
    { 22, 49, 293.15, 2e+06, 0.0203455, 0.000622081, 3.26846, 0.00161319 },
    { 22, 49, 293.15, 3e+07, 0.0120206, 0.000367541, 1.14093, 0.0714159 },
    { 26, 0, 293.15, 1500, 0.787314, 0.000597505, 0.315151, 0.0168064 },
    { 26, 0, 293.15, 30000, 1.19516, 0.000907025, 0.726229, 0.0243163 },
    { 26, 0, 293.15, 2e+06, 0.427847, 0.0003247, 0.0930677, 0.00257011 },
    { 26, 0, 293.15, 3e+07, 0.275935, 0.000209411, 0.0387111, 0.0887562 },
    { 38, 88, 293.15, 1500, 0.77598, 1.7559e-06, 1.68937e-09, 0.000256256 },
    { 38, 88, 293.15, 30000, 0.838489, 1.89735e-06, 1.97251e-09, 0.0175788 },
    { 38, 88, 293.15, 2e+06, 0.594661, 1.34561e-06, 9.92116e-10, 0.00493877 },
    { 38, 88, 293.15, 3e+07, 0.35317, 7.99158e-07, 3.49938e-10, 0.0247145 },
    { 48, 113, 293.15, 1500, 0.663971, 0.031839, 8.91706, 1.5816 },
    { 48, 113, 293.15, 30000, 0.545733, 0.0261692, 6.02398, 0.709978 },
    { 48, 113, 293.15, 2e+06, 0.317059, 0.0152038, 2.03332, 0.0496556 },
    { 48, 113, 293.15, 3e+07, 0.328003, 0.0157285, 2.1761, 0.0219177 },
    { 92, 0, 293.15, 1500, 1.01756, 0.0662899, 9.89713, 1.94395 },
    { 92, 0, 293.15, 30000, 0.776282, 0.0505714, 5.76003, 0.437703 },
    { 92, 0, 293.15, 2e+06, 0.404611, 0.0263587, 1.56481, 0.620944 },
    { 92, 0, 293.15, 3e+07, 0.381067, 0.0248249, 1.388, 0.855301 },
  };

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

  //At one energy, with the size of the imaginary part and absorption at that
  //energy:
  struct Values {
    double re, im, inc, abs;
    double scat() const { return NC::k4Pi*( re*re+im*im ) + inc; }
  };

  Values eval( const NCAC::Data& data, double ekin )
  {
    return { evalCurve( NCAC::cohScatLenReal( data ), ekin ),
             -evalCurve( NCAC::cohScatLenImag( data ), ekin ),
             evalCurve( NCAC::incohXS( data ), ekin ),
             ( evalCurve( NCAC::captureXSTimesSqrtE( data ), ekin )
               /std::sqrt( ekin ) ) };
  }

  Values eval( const NC::AtomData& atom, NC::Temperature temp, double ekin )
  {
    return eval( atom.createEnergyDependencyData( temp ), ekin );
  }

  //Largest error, relative to all scattering (at least 0.02 barn), or to
  //absorption plus 1% of all scattering:
  double error( const Values& v, const Values& r )
  {
    const double scat = NC::ncmax( 0.02, r.scat() );
    const double b = std::sqrt( scat/NC::k4Pi );
    return NC::ncmax( NC::ncmax( NC::ncabs( v.re-r.re )/b,
                                 NC::ncabs( v.im-r.im )/b ),
                      NC::ncabs( v.inc-r.inc )/scat,
                      NC::ncabs( v.abs-r.abs )/( r.abs+0.01*scat ) );
  }

  double tolerance( double ekin )
  {
    return ekin <= 5.0 ? 5e-5 : ( ekin <= 20.0 ? 5e-4 : 5e-3 );
  }

  NC::AtomDataSP getAtom( unsigned Z, unsigned A = 0 )
  {
    auto res = NC::AtomDB::getIsotopeOrNatElem( Z, A );
    REQUIRE( res != nullptr );
    return res;
  }

  NC::AtomDataSP getAtom( const std::string& name )
  {
    auto res = NC::AtomDB::getIsotopeOrNatElem( name );
    REQUIRE( res != nullptr );
    return res;
  }

  void testRefVals()
  {
    bool ok = true;
    for ( auto& r : refvals ) {
      const auto v = eval( getAtom( r.Z, r.A ), NC::Temperature{ r.temp },
                           r.ekin );
      const double err = error( v, { r.re, r.im, r.inc, r.abs } );
      if ( !( err <= tolerance( r.ekin ) ) ) {
        ok = false;
        std::cout << "Too large error for Z=" << r.Z << " A=" << r.A << " T="
                  << r.temp << " E=" << r.ekin << ": " << err << std::endl;
      }
    }
    REQUIRE( ok );
    std::cout << "Reference values OK" << std::endl;
  }

  void testCurve( const NC::CubicCurve& f )
  {
    REQUIRE( f.x.size() >= 2 && f.c.size() == 4*( f.x.size()-1 ) );
    REQUIRE( NC::nc_is_grid( f.x ) );
    for ( auto& c : f.c )
      REQUIRE( std::isfinite( c ) );
    //No steps:
    for ( std::size_t i = 0; i+8 <= f.c.size(); i += 4 ) {
      const double y0 = f.c[i]+f.c[i+1]+f.c[i+2]+f.c[i+3], y1 = f.c[i+4];
      REQUIRE( NC::floateq( y0, y1, 1e-9, 1e-9 ) );
    }
  }

  //Never negative (after a multiplication with sign), except for the rounding
  //errors of curves which touch zero:
  void testSign( const NC::CubicCurve& f, double sign )
  {
    for ( std::size_t i = 0; i+1 < f.x.size(); ++i ) {
      const double * c = &f.c[4*i];
      const double m = ( NC::ncabs( c[0] ) + NC::ncabs( c[1] )
                         + NC::ncabs( c[2] ) + NC::ncabs( c[3] ) );
      for ( auto k : NC::ncrange( 21 ) ) {
        const double u = 0.05*k;
        const double y = c[0] + u*( c[1] + u*( c[2] + u*c[3] ) );
        REQUIRE( sign*y >= -1e-14*m );
      }
    }
  }

  void testAtom( const NC::AtomData& atom, NC::Temperature temp )
  {
    const auto data = atom.createEnergyDependencyData( temp );
    REQUIRE( NCAC::temperature( data ) == temp );
    REQUIRE( atom.createEnergyDependencyData( temp ) == data );
    for ( const NC::CubicCurve& f : { NCAC::cohScatLenReal( data ),
                                      NCAC::cohScatLenImag( data ),
                                      NCAC::incohXS( data ),
                                      NCAC::captureXSTimesSqrtE( data ) } )
      testCurve( f );
    testSign( NCAC::cohScatLenImag( data ), -1.0 );
    testSign( NCAC::incohXS( data ), 1.0 );
    testSign( NCAC::captureXSTimesSqrtE( data ), 1.0 );
    for ( auto e : NC::logspace( -6, 8, 500 ) )
      REQUIRE( eval( data, e ).scat() > 0.0 );
    if ( temp != kRoomTemp )
      return;
    //Same as the constants at 2200m/s, but the incoherent part is never below
    //what is left due to the thermal motion:
    const double abs = atom.captureXS().dbl();
    const Values constants{ atom.coherentScatLen(), kImPerAbs*abs,
                            atom.incoherentXS().dbl(), abs };
    REQUIREFLTEQ( constants.scat(), atom.scatteringXS().dbl() );
    const auto v = eval( data, kE2200 );
    REQUIREFLTEQ( v.re, constants.re );
    REQUIREFLTEQ( v.im, constants.im );
    REQUIREFLTEQ( v.abs, constants.abs );
    REQUIRE( error( v, constants ) < 2e-4 );
  }

  void testDB()
  {
    std::cout << "Atoms with constant values:";
    unsigned n = 0;
    for ( auto& za : NC::AtomDB::getAllEntries() ) {
      auto atom = getAtom( za.first, za.second );
      testAtom( atom, kRoomTemp );
      auto data = atom->createEnergyDependencyData( kRoomTemp );
      if ( NCAC::cohScatLenReal( data )->x.size() == 2
           && NCAC::cohScatLenReal( data )->c[1] == 0.0 )
        std::cout << ' ' << atom->description( false );
      else
        ++n;
    }
    std::cout << "\nAll others: " << n << std::endl;
    for ( auto& name : { "H", "Al", "Cd", "Sm", "U", "Dy164" } )
      for ( double t : { 0.001, 1.0, 77.0, 3000.0, 1e6 } )
        testAtom( getAtom( name ), NC::Temperature{ t } );
    std::cout << "Database OK" << std::endl;
  }

  void testConstantAtom()
  {
    //Without energy dependency, all is constant and absorption follows 1/v:
    NCADB::ElementBuilder b;
    b.Z = 48;
    b.mass = NC::AtomMass{ 112.4 };
    b.coherentScatLen = { 4.87 };
    b.incoherentXS = NC::SigmaBound{ 3.46 };
    b.captureXS = NC::SigmaAbsorption{ 2520 };
    auto atom = NCADB::buildAtomData( std::move( b ) );
    testAtom( atom, kRoomTemp );
    for ( double e : { 1e-6, 0.178, 1e3, 1e8 } ) {
      const auto v = eval( atom, NC::Temperature{ 20.0 }, e );
      REQUIREFLTEQ( v.re, 0.487 );
      REQUIREFLTEQ( v.im, 0.0700701762 );
      REQUIREFLTEQ( v.inc, 3.46 );
      REQUIREFLTEQ( v.abs, 2520*std::sqrt( kE2200/e ) );
    }
    std::cout << "Constant atom OK" << std::endl;
  }

  void testMixtures()
  {
    using NCADB::ComponentList;
    auto cd = getAtom( "Cd" ), al = getAtom( "Al" ), h = getAtom( "H" );
    auto cd113 = getAtom( "Cd113" );
    auto cdal = NCADB::buildAtomData( { { 0.3, cd }, { 0.7, al } } );
    for ( auto& comps : { ComponentList{ { 0.3, cd }, { 0.7, al } },
                          ComponentList{ { 0.3, cd }, { 0.7, cd113 } },
                          ComponentList{ { 0.01, getAtom( "Gd" ) },
                                         { 0.09, getAtom( "U" ) },
                                         { 0.4, getAtom( "In" ) },
                                         { 0.5, h } },
                          ComponentList{ { 0.5, cdal }, { 0.5, h } } } ) {
      auto mix = NCADB::buildAtomData( ComponentList( comps ) );
      REQUIRE( mix->nComponents() == comps.size() );
      for ( double t : { 20.0, 293.15, 600.0 } ) {
        const NC::Temperature temp{ t };
        testAtom( mix, temp );
        for ( auto e : NC::logspace( -4, 6, 2000 ) ) {
          Values r{ 0.0, 0.0, 0.0, 0.0 };
          double scat = 0.0;
          for ( auto& c : comps ) {
            const auto v = eval( c.data, temp, e );
            r.re += c.fraction*v.re;
            r.im += c.fraction*v.im;
            r.abs += c.fraction*v.abs;
            scat += c.fraction*v.scat();
          }
          r.inc = scat - r.scat();
          REQUIRE( error( eval( mix, temp, e ), r ) <= 0.25*tolerance( e ) );
        }
      }
    }
    //Not a mixture if all components are the same:
    REQUIRE( NCADB::buildAtomData( ComponentList{ { 0.3, cd },
                                                  { 0.7, cd } } ) == cd );
    std::cout << "Mixtures OK" << std::endl;
  }

  void testValuesFromUsers()
  {
    //Resonances remain, no matter which values are provided:
    auto cd = getAtom( "Cd" );
    NC::AtomDBExtender db;
    db.addData( "X1 is Cd" );
    db.addData( "Cd 112.4u 5fm 4b 2000b" );
    db.addData( "X2 is 0.5 Cd 0.5 Al" );
    REQUIRE( db.lookupAtomData( "X1" ) == cd );
    auto cd2 = db.lookupAtomData( "Cd" );
    testAtom( cd2, kRoomTemp );
    const auto v1 = eval( cd, kRoomTemp, 89.6 );
    const auto v2 = eval( cd2, kRoomTemp, 89.6 );
    REQUIRE( error( v1, v2 ) < 0.05 );
    REQUIRE( v1.scat() > 100*cd->scatteringXS().dbl() );
    auto x2 = db.lookupAtomData( "X2" );
    REQUIRE( x2->getComponent( 0 ).data == getAtom( "Al" )
             && x2->getComponent( 1 ).data == cd2 );
    testAtom( x2, kRoomTemp );
    //Same objects if the values are the same:
    NC::AtomDBExtender db2;
    db2.addData( "Cd 112.4u 5.0fm 4.0b 2000b" );
    REQUIRE( db2.lookupAtomData( "Cd" ) == cd2 );
    db2.addData( "Cd 112.4u 5.0fm 4.0000000000001b 2000b" );
    REQUIRE( !db2.lookupAtomData( "Cd" )->sameValuesAs( cd2 ) );
    db2.addData( "Cd " + NC::AtomDB::atomDBDataString( cd ) );
    REQUIRE( db2.lookupAtomData( "Cd" )->sameValuesAs( cd ) );
    std::cout << "Values from users OK" << std::endl;
  }

  bool isConstant( const NC::AtomData& atom )
  {
    const auto data = atom.createEnergyDependencyData( kRoomTemp );
    return ( NCAC::cohScatLenReal( data )->x.size() == 2
             && NCAC::captureXSTimesSqrtE( data )->x.size() == 2 );
  }

  void testKeywordConstant()
  {
    auto cd = getAtom( "Cd" ), al = getAtom( "Al" ), h3 = getAtom( "H3" );
    REQUIRE( !isConstant( cd ) && !isConstant( al ) && isConstant( h3 ) );
    const std::string mix = "X is 0.3 Cd 0.7 Al", values = "Cd 112u 5fm 4b 9b";
    NC::OptionalAtomDataSP cd_constant;
    for ( auto i : NC::ncrange( 3 ) ) {
      //All atoms, no matter where the line is:
      NC::AtomDBExtender db;
      if ( i == 0 )
        db.addData( "constant" );
      db.addData( mix );
      if ( i == 1 )
        db.addData( "constant" );
      db.addData( "X9 is Cd" );
      if ( i == 2 )
        db.addData( "constant" );
      auto x = db.lookupAtomData( "X" );
      REQUIRE( x->nComponents() == 2 && isConstant( x ) );
      REQUIRE( isConstant( x->getComponent( 0 ).data ) );
      REQUIRE( isConstant( x->getComponent( 1 ).data ) );
      REQUIRE( isConstant( db.lookupAtomData( "Cd113" ) ) );
      REQUIRE( db.lookupAtomData( "H3" ) == h3 );
      //Always the same object, with the same values:
      auto c = db.lookupAtomData( "Cd" );
      REQUIRE( db.lookupAtomData( "X9" ) == c );
      REQUIRE( !cd_constant || c == cd_constant );
      cd_constant = c;
      REQUIRE( isConstant( c ) && !c->sameValuesAs( cd ) );
      REQUIRE( c->averageMassAMU() == cd->averageMassAMU()
               && c->coherentScatLen() == cd->coherentScatLen()
               && c->captureXS() == cd->captureXS()
               && c->incoherentXS() == cd->incoherentXS() );
    }
    for ( bool first : { true, false } ) {
      //Only a given label, not its isotopes, or other atoms it is part of:
      NC::AtomDBExtender db;
      if ( first )
        db.addData( "Cd constant" );
      db.addData( mix );
      db.addData( values );
      db.addData( "X1 is Cd" );
      if ( !first )
        db.addData( "Cd constant" );
      auto x = db.lookupAtomData( "X" );
      REQUIRE( x->getComponent( 0 ).data == al );
      REQUIRE( x->getComponent( 1 ).data->sameValuesAs( *cd_constant ) );
      REQUIRE( isConstant( db.lookupAtomData( "Cd" ) ) );
      REQUIRE( db.lookupAtomData( "Cd" )->captureXS().dbl() == 9.0 );
      REQUIRE( db.lookupAtomData( "X1" ) == db.lookupAtomData( "Cd" ) );
      REQUIRE( db.lookupAtomData( "Cd113" ) == getAtom( "Cd113" ) );
    }
    {
      //A mixture, but not the atoms it is made of, and an isotope with two
      //names:
      NC::AtomDBExtender db;
      db.addData( mix );
      db.addData( "X constant" );
      db.addData( "D constant" );
      auto x = db.lookupAtomData( "X" );
      REQUIRE( isConstant( x ) && isConstant( x->getComponent( 1 ).data ) );
      REQUIRE( db.lookupAtomData( "Cd" ) == cd );
      REQUIRE( isConstant( db.lookupAtomData( "H2" ) ) );
      REQUIRE( isConstant( db.lookupAtomData( "D" ) ) );
      REQUIRE( db.lookupAtomData( "H" ) == getAtom( "H" ) );
    }
    std::cout << "Keyword \"constant\" OK" << std::endl;
  }

  void testCaches()
  {
    //Atoms of the database are always the same, until caches are cleared:
    const auto uid = getAtom( "Cd" )->getUniqueID();
    for ( auto& za : NC::AtomDB::getAllEntries() )
      getAtom( za.first, za.second );
    auto cd = getAtom( "Cd" );
    REQUIRE( cd->getUniqueID() == uid );
    auto data = cd->createEnergyDependencyData( kRoomTemp );
    REQUIRE( cd->createEnergyDependencyData( kRoomTemp ) == data );
    NC::clearCaches();
    REQUIRE( getAtom( "Cd" )->getUniqueID() != uid );
    REQUIRE( cd->createEnergyDependencyData( kRoomTemp ) != data );
    //No longer in the cache, but still usable:
    REQUIRE( eval( data, 0.178 ).abs > 7000.0 );
    std::cout << "Caches OK" << std::endl;
  }
}

int main()
{
  testRefVals();
  testDB();
  testConstantAtom();
  testMixtures();
  testValuesFromUsers();
  testKeywordConstant();
  testCaches();
  return 0;
}
