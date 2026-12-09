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

//Test of NCPluginBoilerplate.hh for static plugins: two plugins linked into
//one binary (the other one is in NCOtherPlugin.cc).

#define NCPLUGIN_NAME DummyA
#define NCPLUGIN_STATIC
#define NCPLUGIN_BOILERPLATE_CC
#include "NCrystal/NCPluginBoilerplate.hh"
#include <iostream>

extern "C" void ncplugin_register_DummyB();

void NCP::registerPlugin()
{
  std::cout<<"Registering "<<pluginName()<<std::endl;
}

int main()
{
  NC::Plugins::loadBuiltinPlugin( "DummyA", ncplugin_register_DummyA );
  NC::Plugins::loadBuiltinPlugin( "DummyB", ncplugin_register_DummyB );
  for ( auto& e : NC::Plugins::loadedPlugins() )
    if ( e.pluginName == "DummyA" || e.pluginName == "DummyB" )
      std::cout<<"Loaded "<<e.pluginName<<" (builtin: "
               <<( e.pluginType == NC::Plugins::PluginType::Builtin
                   ? "yes" : "no" )<<")"<<std::endl;
  return 0;
}
