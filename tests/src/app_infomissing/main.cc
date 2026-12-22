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

#include "NCrystal/factories/NCFactImpl.hh"
#include <iostream>

namespace NC = NCrystal;

//Test that Info methods give clear errors when the requested information is
//missing (in all builds, not just debug builds).

namespace {
  void tryCall( const char * name, std::function<void()> fct )
  {
    std::cout << "  " << name << ": ";
    try {
      fct();
      std::cout << "OK" << std::endl;
    } catch ( NC::Error::Exception& e ) {
      std::cout << e.getTypeName() << ": " << e.what() << std::endl;
    }
  }

  void testInfo( const char * cfgstr )
  {
    std::cout << "Testing \"" << cfgstr << "\":" << std::endl;
    auto info = NC::FactImpl::createInfo( NC::MatCfg( cfgstr ) );
    const NC::Info& i = info;
    const NC::NeutronEnergy ekin{ 0.025 };
    tryCall( "getTemperature", [&i](){ i.getTemperature(); } );
    tryCall( "getStructureInfo", [&i](){ i.getStructureInfo(); } );
    tryCall( "dspacingFromHKL", [&i](){ i.dspacingFromHKL(1,1,1); } );
    tryCall( "hklList", [&i](){ i.hklList(); } );
    tryCall( "nHKL", [&i](){ i.nHKL(); } );
    tryCall( "hklBegin", [&i](){ i.hklBegin(); } );
    tryCall( "hklDLower", [&i](){ i.hklDLower(); } );
    tryCall( "hklDUpper", [&i](){ i.hklDUpper(); } );
    tryCall( "hklDMinVal", [&i](){ i.hklDMinVal(); } );
    tryCall( "hklDMaxVal", [&i](){ i.hklDMaxVal(); } );
    tryCall( "hklInfoType", [&i](){ i.hklInfoType(); } );
    tryCall( "hklListIsFullyInitialised",
             [&i](){ i.hklListIsFullyInitialised(); } );
    tryCall( "hklListPartialCalc", [&i](){ i.hklListPartialCalc(); } );
    tryCall( "getBraggThreshold", [&i](){ i.getBraggThreshold(); } );
    tryCall( "xsectScatNonBragg", [&i,ekin](){ i.xsectScatNonBragg(ekin); } );
  }
}

int main()
{
  testInfo( "Al_sg225.ncmat" );
  testInfo( "gasmix::He" );
  testInfo( "LiquidWaterH2O_T293.6K.ncmat" );
  testInfo( "phases<0.5*Al_sg225.ncmat&0.5*gasmix::He>" );
  testInfo( "phases<0.5*Al_sg225.ncmat;temp=100K&0.5*gasmix::He>" );
  return 0;
}
