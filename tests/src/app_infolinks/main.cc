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

#include "NCrystal/factories/NCFact.hh"
#include <iostream>

namespace NC = NCrystal;
#define REQUIRE(x) nc_assert_always(x)

int main()
{
  //AtomInfo <-> DynamicInfo links must point into the final Info, for few
  //atoms (SmallVector inline storage) as well as many (heap storage):
  for ( auto fn : { "Al_sg225.ncmat", "NaCl_sg225_SodiumChloride.ncmat",
                    "Na4Si3Al3O12Cl_sg218_Sodalite.ncmat" } ) {
    auto info = NC::createInfo( std::string("stdlib::") + fn );
    const auto& ais = info->getAtomInfos();
    const auto& dis = info->getDynamicInfoList();
    REQUIRE( ais.size() == dis.size() );
    for ( auto& ai : ais ) {
      const NC::DynamicInfo* di = ai.correspondingDynamicInfo();
      REQUIRE( di != nullptr );
      REQUIRE( di->correspondingAtomInfo() == &ai );
      REQUIRE( di->atom().index == ai.atom().index );
    }
    for ( auto& di : dis )
      REQUIRE( di->correspondingAtomInfo()->correspondingDynamicInfo()
               == di.get() );
    std::cout << fn << ": " << ais.size() << " linked atoms OK\n";
  }
  return 0;
}
