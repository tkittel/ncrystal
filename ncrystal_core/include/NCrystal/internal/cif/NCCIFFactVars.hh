#ifndef NCrystal_CIFFactVars_hh
#define NCrystal_CIFFactVars_hh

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

#include "NCrystal/internal/cif/NCCIFLoad.hh"
#include "NCrystal/internal/cif/NCCIFToNCMAT.hh"
#include "NCrystal/internal/cfgutils/NCFactCfg.hh"

namespace NCRYSTAL_NAMESPACE {

  namespace CIF {

    ////////////////////////////////////////////////////////////////////
    // Variables "cif.<name>" for the options of loading crystals from //
    // CIF data and writing NCMAT text, and the configurations made    //
    // from their values.                                              //
    ////////////////////////////////////////////////////////////////////

    struct CIFFactVars final : private NoCopyMove {
      CIFFactVars();
      FactCfg::VarBool permissive;
      FactCfg::VarCustom spacegroup;//e.g. "P 62 2 @ 0 0 4" for "P 62 2 (0 0 4)"
      FactCfg::VarCustom refiner;//"none" (also for "0") or a refiner name
      FactCfg::VarLength tol_symprec;
      FactCfg::VarDbl tol_uij;
      FactCfg::VarDbl tol_occu;
      FactCfg::VarBool nomerge;
      FactCfg::VarCustom remap;//several separated by '@'
      FactCfg::VarTemp uisotemp;
      FactCfg::VarTemp fallbackdt;
      FactCfg::VarCustom atomdata;//lines separated by '@'

      //FIXME: We must ultimately check whether this is used:
      FactCfg::VarDefList defs() const;

      //Raw string values (as in cfg-strings), without value for the
      //defaults:
      struct RawValues {
        StrView permissive, spacegroup, refiner, tol_symprec, tol_uij,
          tol_occu, nomerge, remap, uisotemp, fallbackdt, atomdata;
      };

      //Configurations from raw values. Fields without variables (quiet and
      //database_id) keep their defaults:
      CIFLoadCfg loadCfg( const RawValues& ) const;
      NCMATWriteCfg writeCfg( const RawValues& ) const;
    };

  }
}

#endif
