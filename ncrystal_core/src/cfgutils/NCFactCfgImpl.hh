#ifndef NCrystal_FactCfgImpl_hh
#define NCrystal_FactCfgImpl_hh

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

#include "NCrystal/internal/cfgutils/NCCfgVars.hh"

//Private header of the cfgutils component: access to the registry of factory
//cfg-variables (implemented in NCFactCfg.cc) for the parser, CfgManip and the
//documentation listings.

namespace NCRYSTAL_NAMESPACE {
  namespace FactCfg {
    namespace detail {

      Optional<Cfg::VarId> varIdFromName( StrView fullname );
      VectS varNamesWithPrefix( StrView prefix );//sorted, without prefix
      SmallVector<Cfg::VarId,16> allVarIdsSortedByName();
      const Optional<std::string>& defaultValue( Cfg::VarId );//normalised
      void streamValueJSON( Cfg::VarId, std::ostream&,
                            const std::string& normalised );

      //For documentation (sorted by prefix, then by variable name):
      //Details are available via Cfg::varInfo(varid):
      struct VarDoc {
        Cfg::VarId varid;
        StrView name;
      };
      struct VarDocGroup {
        std::string prefix, factoryDescr;
        SmallVector<VarDoc,8> vars;
      };
      SmallVector<VarDocGroup,4> docs();
    }
  }
}

#endif
