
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

#ifndef NCPlugin_Factory_hh
#define NCPlugin_Factory_hh

#include "NCrystal/NCPluginBoilerplate.hh"//Common stuff (includes NCrystal
                                          //public API headers, sets up
                                          //namespaces and aliases)
#include "NCrystal/internal/cfgutils/NCFactCfg.hh"//helpers for cfg-variables

namespace NCPluginNamespace {

  //Factory which implements logic of how the physics model provided by the
  //plugin should be combined with existing models in NCrystal:

  class PluginFactory final : public NC::FactImpl::ScatterFactory {
  public:
    const char * name() const noexcept override;

    //Cfg-string variables provided by the factory (see below):
    std::string cfgVarPrefix() const override;
    NC::FactCfg::VarDefList cfgVarDefs() const override;

    NC::Priority query( const NC::FactImpl::ScatterRequest& ) const override;
    NC::ProcImpl::ProcPtr produce( const NC::FactImpl::ScatterRequest& ) const override;

  private:
    //Cfg-string variables are for settings chosen per use of a material rather
    //than properties of the material itself (e.g. sample properties or model
    //options). This one is used like:
    //
    //   "somefile.ncmat;dummyplugin.cutoffshape=smooth"
    //
    //The prefix (here the lower-cased plugin name) must match
    //[a-z][a-z0-9_]{2,15}. More variables are added the same way, e.g. with
    //VarDbl, VarLength or VarTemp (see NCrystal/internal/cfgutils/NCFactCfg.hh):
    NC::FactCfg::VarChoice m_cutoffshape{
      pluginNameLowerCase(), "cutoffshape",
      "Shape of the wavelength cutoff of the model (hard or smooth).",
      { "hard", "smooth" }, std::string("hard") };
  };
}

#endif
