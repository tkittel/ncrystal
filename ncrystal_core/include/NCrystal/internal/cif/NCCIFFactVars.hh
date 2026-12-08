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
      FactCfg::VarCustom block;//data block name (without "data_")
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

      //Definitions of all the variables (for registration):
      FactCfg::VarDefList defs() const;

      //Raw string values (as in cfg-strings), without value for the
      //defaults:
      struct RawValues {
        StrView permissive, block, spacegroup, refiner, tol_symprec, tol_uij,
          tol_occu, nomerge, remap, uisotemp, fallbackdt, atomdata;
      };

      //Configuration from raw values. Fields without variables (quiet and
      //database_id) keep their defaults:
      CIFLoadCfg loadCfg( const RawValues& ) const;

      //Configuration from the values of a request (e.g. an InfoRequest):
      template<class TRequest>
      CIFLoadCfg loadCfgOfRequest( const TRequest& ) const;
    };

  }
}

////////////////////////////
// Inline implementations //
////////////////////////////

namespace NCRYSTAL_NAMESPACE {
  namespace CIF {
    template<class TRequest>
    inline CIFLoadCfg CIFFactVars::loadCfgOfRequest( const TRequest& req ) const
    {
      std::vector<Optional<std::string>> strs;
      strs.reserve( 12 );//(no reallocations, the raw values refer to these)
      auto get = [&strs,&req]( const auto& var )
      {
        nc_assert_always( strs.size() < strs.capacity() );
        strs.push_back( var.getStr( req ) );
        const auto& s = strs.back();
        return s.has_value() ? StrView( s.value() ) : StrView();
      };
      RawValues rv;
      rv.permissive = get( permissive );
      rv.block = get( block );
      rv.spacegroup = get( spacegroup );
      rv.refiner = get( refiner );
      rv.tol_symprec = get( tol_symprec );
      rv.tol_uij = get( tol_uij );
      rv.tol_occu = get( tol_occu );
      rv.nomerge = get( nomerge );
      rv.remap = get( remap );
      rv.uisotemp = get( uisotemp );
      rv.fallbackdt = get( fallbackdt );
      rv.atomdata = get( atomdata );
      return loadCfg( rv );
    }
  }
}

#endif
