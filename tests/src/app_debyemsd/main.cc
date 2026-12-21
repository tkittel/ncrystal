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

int main(int,char**) {

  testHeatCapacity();

  for (double mass: {1.00794,26.981539,238.02891})
    for (double debyetemp: {100.,410.3542,2000.})
      for (double temp: {0.,10.,150.,293.15,1000.})
        std::cout<<"sqrt(MSD[m="<<mass<<"u, Tdebye="<<debyetemp<<"K, T="<<temp<<"K]) = "
                 <<std::sqrt(NCrystal::debyeIsotropicMSD(NCrystal::DebyeTemperature{debyetemp},
                                                         NCrystal::Temperature{temp},
                                                         NCrystal::AtomMass{mass}))<<"Aa"<<std::endl;

}
