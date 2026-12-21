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

#include "NCrystal/internal/vdos/NCVDOSEval.hh"
#include "NCrystal/internal/dyninfoutils/NCDynInfoUtils.hh"
#include "NCrystal/internal/phys_utils/NCDebyeMSD.hh"
#include "NCrystal/internal/utils/NCMath.hh"
#include <iostream>

namespace NC = NCrystal;
namespace NCV = NCrystal::VDOS;

#define REQUIRE(x) nc_assert_always(x)

namespace {

  NCV::VDOSEval debyeEval( double tdebye, double temp )
  {
    return NCV::VDOSEval( NC::DynInfoUtils::createVDOSDebye( NC::DebyeTemperature{ tdebye },
                                                            NC::Temperature{ temp },
                                                            NC::SigmaBound{ 1.0 },
                                                            NC::AtomMass{ 12.0 } ) );
  }

  void testDebyeLimits()
  {
    //The VDOS of createVDOSDebye is exactly Debye-like below 0.99*TDebye, so
    //at low T the result must follow the T^3 law, and at high T the series
    //Cv=3*(1-x^2/20+x^4/560) with x=TDebye/T:
    const double td = 300.0;
    for ( double t : { 0.1, 1.0, 3.0, 6.0 } ) {
      //t=6.0 integrates the parabolic part piecewise, the lower t values use
      //its exact limit:
      const double cv = debyeEval( td, t ).calcHeatCapacity();
      const double expected = 12.0 * NC::kPi * NC::kPi * NC::kPi * NC::kPi
        / 5.0 * NC::nccube( t / td );
      std::cout << "Debye T=" << t << "K: Cv=" << NC::fmt( cv, "%.10g" )
                << " T^3 law: " << NC::fmt( expected, "%.10g" ) << std::endl;
      REQUIRE( NC::floateq( cv, expected, 1e-5, 0.0 ) );
    }
    for ( double t : { 3000.0, 30000.0 } ) {
      const double cv = debyeEval( td, t ).calcHeatCapacity();
      const double x2 = NC::ncsquare( td / t );
      const double expected = 3.0 * ( 1.0 - x2 / 20.0 + x2 * x2 / 560.0 );
      std::cout << "Debye T=" << t << "K: Cv=" << NC::fmt( cv, "%.10g" )
                << " high-T series: " << NC::fmt( expected, "%.10g" )
                << std::endl;
      REQUIRE( NC::floateq( cv, expected, 1e-7, 0.0 ) );
    }
  }

  void testDebyeFunction()
  {
    //Compare with debyeHeatCapacity (the createVDOSDebye spectrum ends with a
    //linear ramp over one bin centred on the Debye energy, which differs from
    //the ideal Debye model only to second order in the bin width):
    const double td = 300.0;
    for ( double t : { 2.0, 10.0, 30.0, 100.0, 300.0, 1000.0 } ) {
      const double cv = debyeEval( td, t ).calcHeatCapacity();
      const double cvd = NC::debyeHeatCapacity( NC::DebyeTemperature{ td },
                                                NC::Temperature{ t } );
      std::cout << "Debye T=" << t << "K: Cv=" << NC::fmt( cv, "%.10g" )
                << " debyeHeatCapacity: " << NC::fmt( cvd, "%.10g" )
                << std::endl;
      REQUIRE( NC::floateq( cv, cvd, 1e-5, 0.0 ) );
    }
  }

  void testClone()
  {
    //A clone must give exactly the same as an evaluator created at its
    //temperature:
    const auto orig = debyeEval( 250.0, 20.0 );
    for ( double t : { 1.0, 20.0, 293.15, 2000.0 } ) {
      const auto clone = orig.cloneWithTemperature( NC::Temperature{ t } );
      const auto ref = debyeEval( 250.0, t );
      REQUIRE( clone.temperature() == ref.temperature() );
      REQUIRE( clone.kT() == ref.kT() );
      REQUIRE( clone.elementMassAMU() == ref.elementMassAMU() );
      REQUIRE( clone.originalIntegral() == ref.originalIntegral() );
      REQUIRE( clone.calcGamma0() == ref.calcGamma0() );
      REQUIRE( clone.getMSD() == ref.getMSD() );
      REQUIRE( clone.calcEffectiveTemperature()
               == ref.calcEffectiveTemperature() );
      REQUIRE( clone.calcHeatCapacity() == ref.calcHeatCapacity() );
      std::cout << "Clone at T=" << t << "K: Cv="
                << NC::fmt( clone.calcHeatCapacity(), "%.10g" ) << " msd="
                << NC::fmt( clone.getMSD(), "%.10g" ) << std::endl;
    }
    //The original is unaffected:
    REQUIRE( orig.temperature() == NC::Temperature{ 20.0 } );
  }

}

int main()
{
  testDebyeLimits();
  testDebyeFunction();
  testClone();
  return 0;
}
