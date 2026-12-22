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

#include "NCrystal/internal/phys_utils/NCDebyeMSD.hh"
#include "NCrystal/internal/utils/NCMath.hh"
#include <iostream>

namespace NC = NCrystal;

namespace {
  void testHeatCapacity()
  {
    for (double debyetemp: {100.,410.3542,2000.}) {
      for (double temp: {0.,1.,10.,150.,293.15,1000.,1e5}) {
        const double cv = NC::debyeHeatCapacity( NC::DebyeTemperature{debyetemp},
                                                 NC::Temperature{temp} );
        std::cout<<"Cv[Tdebye="<<debyetemp<<"K, T="<<temp<<"K] = "
                 <<NC::fmt(cv,"%.10g")<<std::endl;
        nc_assert_always( cv >= 0.0 && cv < 3.0 );
        //Round trip, except where it is ill-conditioned (dCv/dTdebye->0 as
        //Cv->3, so one ulp in Cv=2.99 is ~2e-14 in Tdebye):
        if ( !( temp > 0.0 ) || cv > 2.99 )
          continue;
        const double td2 = NC::debyeTempFromHeatCapacity( cv, NC::Temperature{temp} ).dbl();
        nc_assert_always( NC::floateq( td2, debyetemp, 1e-9, 0.0 ) );
      }
    }
    for ( auto cv_t : { NC::PairDD(0.0,100.0), NC::PairDD(3.0,100.0),
                        NC::PairDD(-1.0,100.0), NC::PairDD(3.5,100.0),
                        NC::PairDD(1.0,0.0) } ) {
      bool threw = false;
      try {
        NC::debyeTempFromHeatCapacity( cv_t.first, NC::Temperature{cv_t.second} );
      } catch ( NC::Error::BadInput& e ) {
        threw = true;
        std::cout<<"debyeTempFromHeatCapacity(cv="<<cv_t.first<<", T="
                 <<cv_t.second<<"K) -> BadInput: "<<e.what()<<std::endl;
      }
      nc_assert_always( threw );
    }
  }
}

namespace {
  void testEntropyHelpers()
  {
    //harmonicModeEntropy against the plain formula (where it is accurate),
    //and continuity across x=ln(2) where the evaluation changes:
    for ( double x : { 1e-3, 0.1, 0.5, 1.0, 2.0, 5.0, 10.0 } ) {
      const double ref = x / std::expm1( x ) - std::log1p( -std::exp( -x ) );
      const double v = NC::harmonicModeEntropy( x );
      std::cout<<"harmonicModeEntropy("<<x<<") = "<<NC::fmt(v,"%.12g")<<std::endl;
      nc_assert_always( NC::floateq( v, ref, 1e-14, 0.0 ) );
    }
    const double ln2 = std::log( 2.0 );
    const double vlow = NC::harmonicModeEntropy( std::nextafter( ln2, 0.0 ) );
    const double vhigh = NC::harmonicModeEntropy( std::nextafter( ln2, 1.0 ) );
    nc_assert_always( NC::floateq( vlow, vhigh, 1e-14, 0.0 ) );
    //Large x: x*exp(-x) with full relative precision, and no overflows:
    for ( double x : { 40.0, 100.0, 700.0, 1e4 } ) {
      const double v = NC::harmonicModeEntropy( x );
      const double ref = ( x + 1.0 ) * std::exp( -x );//exp(-2x) terms negligible
      std::cout<<"harmonicModeEntropy("<<x<<") = "<<NC::fmt(v,"%.12g")<<std::endl;
      nc_assert_always( NC::floateq( v, ref, 1e-14, 0.0 ) );
    }
    //The full integral is 4*pi^4/45:
    const double full = 4.0 * NC::kPiSq * NC::kPiSq / 45.0;
    for ( double xmax : { 60.0, 100.0, 1e6 } ) {
      const double v = NC::harmonicModeEntropyIntegralE2( xmax );
      nc_assert_always( NC::floateq( v, full, 1e-15, 0.0 ) );
    }
    nc_assert_always( NC::harmonicModeEntropyIntegralE2( 0.0 ) == 0.0 );
    //Just below 60 (integrated numerically), the result is already the full one:
    nc_assert_always( NC::floateq( NC::harmonicModeEntropyIntegralE2( 59.9 ),
                                   full, 1e-14, 0.0 ) );
    //Small xmax: integrate x^2*S(x) numerically with x=u^2 to remove the
    //logarithmic singularity at x=0 (a crude but independent check):
    for ( double xmax : { 0.01, 0.5, 3.0, 20.0 } ) {
      NC::StableSum sum;
      const unsigned n = 200000;
      const double umax = std::sqrt( xmax );
      for ( unsigned i = 0; i < n; ++i ) {
        const double u = ( i + 0.5 ) * umax / n;
        const double x = u * u;
        sum.add( 2.0 * u * x * x * NC::harmonicModeEntropy( x ) * umax / n );
      }
      const double v = NC::harmonicModeEntropyIntegralE2( xmax );
      std::cout<<"harmonicModeEntropyIntegralE2("<<xmax<<") = "
               <<NC::fmt(v,"%.12g")<<std::endl;
      nc_assert_always( NC::floateq( v, sum.sum(), 1e-9, 0.0 ) );
    }
  }

  void testEntropy()
  {
    for (double debyetemp: {100.,410.3542,2000.}) {
      for (double temp: {0.,1.,10.,150.,293.15,1000.,1e5}) {
        const double s = NC::debyeEntropy( NC::DebyeTemperature{debyetemp},
                                           NC::Temperature{temp} );
        std::cout<<"S[Tdebye="<<debyetemp<<"K, T="<<temp<<"K] = "
                 <<NC::fmt(s,"%.10g")<<std::endl;
        nc_assert_always( s >= 0.0 );
        if ( !( temp > 0.0 ) )
          continue;
        const double td2 = NC::debyeTempFromEntropy( s, NC::Temperature{temp} ).dbl();
        nc_assert_always( NC::floateq( td2, debyetemp, 1e-9, 0.0 ) );
      }
    }
    //Low T: S=Cv/3=(4*pi^4/5)*(T/TDebye)^3:
    for ( double temp : { 0.01, 0.1, 1.0 } ) {
      const double s = NC::debyeEntropy( NC::DebyeTemperature{300.0},
                                         NC::Temperature{temp} );
      const double expected = 4.0 * NC::kPiSq * NC::kPiSq / 5.0
        * NC::nccube( temp / 300.0 );
      nc_assert_always( NC::floateq( s, expected, 1e-13, 0.0 ) );
    }
    //High T: the series 4-3*ln(y)+(3/40)*y^2 (y=TDebye/T) must agree with the
    //integral around the switch at y=exp(-9) (~1.2e-4), and hold far below:
    for ( double y : { 1e-4, 1.2e-4, 1.3e-4, 2e-4, 1e-3, 1e-50 } ) {
      const double s = NC::debyeEntropy( NC::DebyeTemperature{ y * 1e6 },
                                         NC::Temperature{ 1e6 } );
      const double expected = 4.0 - 3.0 * std::log( y ) + 0.075 * y * y;
      nc_assert_always( NC::floateq( s, expected, 1e-13, 0.0 ) );
    }
    //Thermodynamic consistency: dS/dT=Cv/T:
    for ( double temp : { 5.0, 50.0, 300.0, 3000.0 } ) {
      const NC::DebyeTemperature td{ 250.0 };
      const double h = temp * 1e-4;
      const double dsdt = ( NC::debyeEntropy( td, NC::Temperature{ temp + h } )
                            - NC::debyeEntropy( td, NC::Temperature{ temp - h } ) )
        / ( 2.0 * h );
      const double cv = NC::debyeHeatCapacity( td, NC::Temperature{ temp } );
      std::cout<<"T="<<temp<<"K: T*dS/dT = "<<NC::fmt(temp*dsdt,"%.7g")
               <<" Cv = "<<NC::fmt(cv,"%.7g")<<std::endl;
      nc_assert_always( NC::floateq( temp * dsdt, cv, 1e-6, 0.0 ) );
    }
    //Round trip at extreme temperatures and entropies:
    for ( auto s_t : { NC::PairDD(1e-20,1.0), NC::PairDD(50.0,1e6),
                       NC::PairDD(500.0,1e6), NC::PairDD(1.0,1e-3) } ) {
      const auto td = NC::debyeTempFromEntropy( s_t.first, NC::Temperature{s_t.second} );
      const double s = NC::debyeEntropy( td, NC::Temperature{s_t.second} );
      std::cout<<"debyeTempFromEntropy(S="<<s_t.first<<", T="<<s_t.second
               <<"K) = "<<NC::fmt(td.dbl(),"%.10g")<<"K"<<std::endl;
      nc_assert_always( NC::floateq( s, s_t.first, 1e-10, 0.0 ) );
    }
    for ( auto s_t : { NC::PairDD(0.0,100.0), NC::PairDD(-1.0,100.0),
                       NC::PairDD(NC::kInfinity,100.0), NC::PairDD(1.0,0.0),
                       NC::PairDD(1e-30,1000.0), NC::PairDD(3000.0,100.0) } ) {
      bool threw = false;
      try {
        NC::debyeTempFromEntropy( s_t.first, NC::Temperature{s_t.second} );
      } catch ( NC::Error::BadInput& e ) {
        threw = true;
        std::cout<<"debyeTempFromEntropy(S="<<s_t.first<<", T="
                 <<s_t.second<<"K) -> BadInput: "<<e.what()<<std::endl;
      }
      nc_assert_always( threw );
    }
  }
}

int main(int,char**) {

  testHeatCapacity();
  testEntropyHelpers();
  testEntropy();

  for (double mass: {1.00794,26.981539,238.02891})
    for (double debyetemp: {100.,410.3542,2000.})
      for (double temp: {0.,10.,150.,293.15,1000.})
        std::cout<<"sqrt(MSD[m="<<mass<<"u, Tdebye="<<debyetemp<<"K, T="<<temp<<"K]) = "
                 <<std::sqrt(NCrystal::debyeIsotropicMSD(NCrystal::DebyeTemperature{debyetemp},
                                                         NCrystal::Temperature{temp},
                                                         NCrystal::AtomMass{mass}))<<"Aa"<<std::endl;

}
