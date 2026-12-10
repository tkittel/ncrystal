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
      //(may be an input text placeholder) as in-memory data with the name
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
                                               QueryImpl::textItem
                                               ( query.at(5) ) );
        os << "null";
        return;
      }
      NCRYSTAL_THROW( BadInput, "Invalid JSON query (correct usage:"
                      " [\"textdata\",\"RAWDATA\",NAME] or [\"textdata\","
                      "\"register\",\"RAWDATA\",NAME,\"RAWDATA\",DATA])" );
    }

    void queryimpl_noexcept( std::ostream& os, const Query& query )
    {
      //["noexcept",...]: runs the remaining items as a query, giving
      //{"result":<its result>} or, if it fails (also for invalid queries),
      //{"error":{"type":TYPE,"message":MSG}} with the error types of the C
      //API (e.g. "BadInput"). An optional first item "warnings_spy",
      //"warnings_collect" or "warnings_quiet" selects whether the warnings
      //emitted (by this thread) while running the query are printed (spy) and
      //whether they are added to the result as "warnings":[...] (spy and
      //collect):
      using WC = Msg::WarningCapture;
      std::size_t i0 = 1;
      Optional<WC::Mode> wcmode;
      if ( query.size() > 1 ) {
        if ( query.at(1) == "warnings_spy" )
          wcmode = WC::Mode::Spy;
        else if ( query.at(1) == "warnings_collect" )
          wcmode = WC::Mode::Collect;
        else if ( query.at(1) == "warnings_quiet" )
          wcmode = WC::Mode::Quiet;
        if ( wcmode.has_value() )
          i0 = 2;
      }
      std::unique_ptr<WC> wc;
      if ( wcmode.has_value() )
        wc = ncmake_unique<WC>( wcmode.value() );
      std::ostringstream res;
      std::string errtype, errmsg;
      try {
        if ( !( query.size() > i0 ) || query.at(i0) == "noexcept" )
          NCRYSTAL_THROW( BadInput, "Invalid JSON query (correct usage:"
                          " [\"noexcept\",KEY,...] or [\"noexcept\",OPT,"
                          "KEY,...] with OPT \"warnings_spy\","
                          " \"warnings_collect\" or \"warnings_quiet\","
                          " and KEY not \"noexcept\")" );
        Query sub;
        for ( auto i : ncrange( i0, query.size() ) )
          sub.push_back( query.at(i) );
        JSONQuery( res, sub );
      } catch ( Error::Exception& e ) {
        errtype = e.getTypeName();
        errmsg = e.what();
      } catch ( std::bad_alloc& ) {
        errtype = "std::bad_alloc";
        errmsg = "out of memory (std::bad_alloc)";
      } catch ( std::runtime_error& e ) {
        errtype = "std::runtime_error";
        errmsg = e.what();
      } catch ( std::exception& e ) {
        errtype = "std::exception";
        errmsg = e.what();
      }
      if ( errtype.empty() ) {
        os << "{\"result\":" << res.str();
      } else {
        os << "{\"error\":{\"type\":";
        streamJSON( os, errtype );
        os << ",\"message\":";
        streamJSON( os, errmsg );
        os << '}';
      }
      if ( wcmode.has_value() && wcmode.value() != WC::Mode::Quiet ) {
        os << ",\"warnings\":";
        streamJSON( os, wc->warnings() );
      }
      os << '}';
    }
  }
  //From NCObjQuery.cc:
  void processInfoHandleQuery( std::ostream&, const Query& );
  void processCreateHandleQuery( std::ostream&, const Query& );
  void processProcessHandleQuery( std::ostream&, const Query& );
  void processRNGHandleQuery( std::ostream&, const Query& );
  void processAtomDBQuery( std::ostream&, const Query& );
}

void NC::JSONQuery( std::ostream& os, const Query& query )
{
  //Input arrays and texts referenced by the query are always discarded
  //afterwards, even if not used or in case of errors:
  struct InputArrayGuard {
    const Query& q;
    ~InputArrayGuard()
    {
      for ( auto& e : q ) {
        discardJSONInputDblVect(e);
        discardJSONInputText(e);
      }
    }
  } input_array_guard{query};

  if ( !query.empty() && query.front() == "noexcept" ) {
    //Validated inside, to also report invalid queries in the result:
    queryimpl_noexcept( os, query );
    return;
  }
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
    VDOS::JSONQuery( os, query );
  } else if ( key == sv_sgsym ) {
    SGSymQuery::JSONQuery( os, query );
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
    processProcessHandleQuery( os, query );
  } else if ( key == sv_rnghandle ) {
    processRNGHandleQuery( os, query );
  } else if ( key == sv_textdata ) {
    queryimpl_textdata( os, query );
  } else if ( key == sv_atomdb ) {
    processAtomDBQuery( os, query );
  } else if ( key == sv_test ) {
    TestQuery::JSONQuery( os, query );
  } else if ( key == sv_isomacroxstable ) {
    XSTable::JSONQuery( os, query );
  } else if ( key == sv_matcfg ) {
    MatCfgQuery::JSONQuery( os, query );
  } else {
    NCRYSTAL_THROW2(BadInput, "Invalid JSON query key: \""<<key<<'"');
  }
}

namespace NCRYSTAL_NAMESPACE {
  //fwd declare functions from NCString.cc:
  namespace HugeVectDB {
    void enable( bool );
    VectD retrieveData( const std::string& );
  }
}

void NC::enableJSONQueryHugeArray( bool f )
{
  HugeVectDB::enable(f);
}

NC::VectD NC::getJSONQueryHugeArray( const std::string& key )
{
  return HugeVectDB::retrieveData(key);
}
