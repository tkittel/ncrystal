#ifndef NCrystal_CfgSplit_hh
#define NCrystal_CfgSplit_hh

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

#include "NCrystal/internal/utils/NCStrView.hh"

namespace NCRYSTAL_NAMESPACE {
  namespace Cfg {

    //Pure splitting of cfg-strings, shared by MatCfg, applyStrCfg and the
    //["matcfg","tokenise",...] query. No knowledge of parameter names or
    //values. Throws BadInput for syntax errors and forbidden characters (with
    //the current error messages). Results are views into the input.

    //"DATANAME[;PARAMS]" or "phases<FRAC1*CFG1&..&FRACN*CFGN>[;PARAMS]":
    struct SplitCfgStr {
      struct Phase {
        StrView fraction;//as written
        StrView cfgstr;//single-phase cfg-string of the phase
      };
      StrView dataname;//empty for multiphase
      std::vector<Phase> phases;//empty for single phase
      StrView params;//after the data name, or after "phases<..>;"
    };
    SplitCfgStr splitCfgStr( StrView );

    //Entries "NAME=VALUE" of a parameter string, separated by ";" (empty
    //entries skipped, names and values trimmed):
    struct CfgParam { StrView name, value; };
    SmallVector<CfgParam,8> splitCfgParams( StrView );

  }
}

#endif
