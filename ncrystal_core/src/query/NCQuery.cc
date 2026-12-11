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

#include "NCrystal/internal/query/NCQuery.hh"
#include "NCrystal/internal/utils/NCString.hh"
#include "NCrystal/internal/utils/NCMsg.hh"
#include "NCrystal/factories/NCFactImpl.hh"
#include "NCrystal/factories/NCDataSources.hh"
#include "NCrystal/internal/minimc/NCMMC_Query.hh"
#include "NCrystal/internal/cfgutils/NCCfgTypes.hh"
#include "NCSABQuery.hh"
#include "NCVDOSQuery.hh"
#include "NCMatCfgQuery.hh"
#include "NCIsoMacroXSTableQuery.hh"
#include "NCUtilQuery.hh"
#include "NCSGSymQuery.hh"
#include "NCCIFQuery.hh"
#include "NCNCMATQuery.hh"
#include "NCTestQuery.hh"
#include "NCQueryImpl.hh"

namespace NC = NCrystal;

namespace NCRYSTAL_NAMESPACE {
  namespace {
    void queryimpl_textdata( std::ostream& os, const Query& query )
    {
      //["textdata","RAWDATA",NAME]: {"content":...,"datatype":...,
      //"path":...} of the text data NAME (path of the file, or null).
      //["textdata","register","RAWDATA",NAME,"RAWDATA",DATA]: registers DATA
      //as in-memory data with the name
      //NAME, result null:
      const auto n = query.size();
      if ( n == 3 && query.at(1) == "RAWDATA" ) {
        auto td = FactImpl::createTextData( query.at(2).to_string() );
        os << "{\"content\":";
        streamJSON( os, std::string( td->rawData().begin(),
                                     td->rawData().end() ) );
        streamJSONDictEntry( os, "datatype", td->dataType() );
        if ( td->getLastKnownOnDiskLocation().has_value() )
          streamJSONDictEntry( os, "path",
                               td->getLastKnownOnDiskLocation().value(),
                               JSONDictPos::LAST );
        else
          streamJSONDictEntry( os, "path", json_null_t{}, JSONDictPos::LAST );
        return;
      }
      if ( n == 6 && query.at(1) == "register" && query.at(2) == "RAWDATA"
           && query.at(4) == "RAWDATA" ) {
        DataSources::registerInMemoryFileData( query.at(3).to_string(),
                                               query.at(5).to_string() );
        os << "null";
        return;
      }
      NCRYSTAL_THROW( BadInput, "Invalid JSON query (correct usage:"
                      " [\"textdata\",\"RAWDATA\",NAME] or [\"textdata\","
                      "\"register\",\"RAWDATA\",NAME,\"RAWDATA\",DATA])" );
    }
  }
  //From NCObjQuery.cc:
  void processInfoHandleQuery( std::ostream&, const Query& );
  void processCreateHandleQuery( std::ostream&, const Query& );
  void processProcessHandleQuery( std::ostream&, const Query&,
                                  const QueryArrays& );
  void processRNGHandleQuery( std::ostream&, const Query& );
  void processAtomDBQuery( std::ostream&, const Query& );
}

void NC::JSONQuery( std::ostream& os, const Query& query,
                    const QueryArrays& arrays )
{
  if ( !query.empty() && query.front() == "noexcept" )
    NCRYSTAL_THROW( BadInput, "The \"noexcept\" query option is only"
                    " available via ncrystal_query (C API)" );
  QueryImpl::validateQuery( query );
  const auto& key = query.front();
  constexpr auto sv_version = StrView::make("version");
  constexpr auto sv_list = StrView::make("list");
  constexpr auto sv_mmc = StrView::make("mmc");
  constexpr auto sv_util = StrView::make("util");
  constexpr auto sv_sab = StrView::make("sab");
  constexpr auto sv_vdos = StrView::make("vdos");
  constexpr auto sv_isomacroxstable = StrView::make("isomacroxstable");
  constexpr auto sv_matcfg = StrView::make("matcfg");
  constexpr auto sv_sgsym = StrView::make("sgsym");
  constexpr auto sv_cif = StrView::make("cif");
  constexpr auto sv_ncmat = StrView::make("ncmat");
  constexpr auto sv_test = StrView::make("test");
  constexpr auto sv_handle = StrView::make("handle");
  constexpr auto sv_infohandle = StrView::make("infohandle");
  constexpr auto sv_createhandle = StrView::make("createhandle");
  constexpr auto sv_textdata = StrView::make("textdata");
  constexpr auto sv_processhandle = StrView::make("processhandle");
  constexpr auto sv_rnghandle = StrView::make("rnghandle");
  constexpr auto sv_atomdb = StrView::make("atomdb");

  if ( !arrays.empty() && key != sv_vdos && key != sv_sgsym
       && key != sv_processhandle && key != sv_test )
    NCRYSTAL_THROW2( BadInput, "JSON query \"" << key
                     << "\" does not take arrays as input" );

  if ( key == sv_mmc ) {
    MiniMC::Query::JSONQuery( os, query );
  } else if ( key == sv_list ) {
    if ( query.size() != 1 )
      NCRYSTAL_THROW(BadInput, "Invalid JSON query (no arguments"
                     " should follow key \"list\")");
    os << "[\"version\", \"util\", \"mmc\", \"sab\", \"vdos\","
          " \"isomacroxstable\", \"matcfg\", \"sgsym\", \"cif\","
          " \"ncmat\", \"handle\", \"createhandle\", \"infohandle\","
          " \"processhandle\", \"rnghandle\","
          " \"atomdb\", \"noexcept\", \"textdata\", \"test\"]";
  } else if ( key == sv_version ) {
    queryimpl_version( os, query );
  } else if ( key == sv_util ) {
    queryimpl_util( os, query );
  } else if ( key == sv_sab ) {
    SAB::JSONQuery( os, query );
  } else if ( key == sv_vdos ) {
    VDOS::JSONQuery( os, query, arrays );
  } else if ( key == sv_sgsym ) {
    SGSymQuery::JSONQuery( os, query, arrays );
  } else if ( key == sv_cif ) {
    CIFQuery::JSONQuery( os, query );
  } else if ( key == sv_ncmat ) {
    NCMATQuery::JSONQuery( os, query );
  } else if ( key == sv_handle ) {
    //["handle","release",ID]: releases query handle ID (cf.
    //QueryImpl::addHandle), result null. ["handle","count"]: the number of
    //handles not released.
    const bool release = ( query.size() == 3 && query.at(1) == "release" );
    if ( !release && !( query.size() == 2 && query.at(1) == "count" ) )
      NCRYSTAL_THROW2(BadInput, "Invalid JSON query (correct usage:"
                      " [\"handle\",\"release\",ID] or"
                      " [\"handle\",\"count\"])");
    if ( release ) {
      QueryImpl::releaseHandle( query.at(2) );
      os << "null";
    } else {
      streamJSON( os, QueryImpl::handleCount() );
    }
  } else if ( key == sv_infohandle ) {
    processInfoHandleQuery( os, query );
  } else if ( key == sv_createhandle ) {
    processCreateHandleQuery( os, query );
  } else if ( key == sv_processhandle ) {
    processProcessHandleQuery( os, query, arrays );
  } else if ( key == sv_rnghandle ) {
    processRNGHandleQuery( os, query );
  } else if ( key == sv_textdata ) {
    queryimpl_textdata( os, query );
  } else if ( key == sv_atomdb ) {
    processAtomDBQuery( os, query );
  } else if ( key == sv_test ) {
    TestQuery::JSONQuery( os, query, arrays );
  } else if ( key == sv_isomacroxstable ) {
    XSTable::JSONQuery( os, query );
  } else if ( key == sv_matcfg ) {
    MatCfgQuery::JSONQuery( os, query );
  } else {
    NCRYSTAL_THROW2(BadInput, "Invalid JSON query key: \""<<key<<'"');
  }
}

namespace NCRYSTAL_NAMESPACE {
  //fwd declare function from NCString.cc:
  namespace HugeVectDB {
    VectD retrieveData( const std::string& );
  }
}

NC::VectD NC::getJSONQueryHugeArray( const std::string& key )
{
  return HugeVectDB::retrieveData(key);
}
