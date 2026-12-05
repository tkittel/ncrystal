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

#include "NCCIFQuery.hh"
#include "NCQueryImpl.hh"
#include "NCrystal/internal/cif/NCCIFUtils.hh"
#include "NCrystal/internal/cif/NCCIFItems.hh"
#include "NCrystal/internal/cif/NCCIFSetting.hh"
#include "NCrystal/internal/cif/NCCIFSites.hh"
#include "NCrystal/internal/cif/NCCIFLoad.hh"
#include "NCrystal/internal/cif/NCCIFToNCMAT.hh"
#include "NCrystal/internal/cif/NCCIFTemperature.hh"
#include "NCrystal/internal/cif/NCNCMATUtils.hh"
#include "NCrystal/internal/cif_fact/NCCIFFact.hh"
#include "NCrystal/factories/NCMatCfg.hh"
#include "NCrystal/internal/utils/NCString.hh"

namespace NC = NCrystal;

namespace NCRYSTAL_NAMESPACE {
  namespace {

    namespace NCC = CIF;

    //Query handle object of CIF data loaded by the ["cif","load",...] query:
    struct LoadedCIF final : QueryImpl::HandleBase {
      NCC::CrystalSpec spec;
      NCC::CIFLoadCfg cfg;
      std::string formula;//chemical formula in the CIF data (or empty)
    };

    //Loads the crystal of CIF data text named name (may be empty), returning
    //the id of the new LoadedCIF query handle:
    std::string loadCIF( StrView name, StrView text, NCC::CIFLoadCfg&& cfg )
    {
      const std::string msgname = ( name.empty() ? std::string("raw CIF data")
                                    : name.to_string() );
      auto td = makeSO<const TextData>( RawStrData( text.to_string() ),
                                        TextData::DataType{ "cif" },
                                        DataSourceName( msgname ) );
      const auto doc = NCC::Document::parse( std::move( td ),
                                             NCC::CIFParseLenient::YES );
      auto res = std::make_shared<LoadedCIF>();
      res->spec = NCC::loadCrystal( doc, cfg );
      if ( name.empty() ) {
        //No name (not "raw CIF data", which is for messages):
        NCC::SourceMetaData md;
        for ( auto& e : res->spec.sourceMetaData )
          if ( e.first != "name" )
            md.push_back( std::move( e ) );
        res->spec.sourceMetaData = std::move( md );
      }
      VectS ignored;
      const NCC::CIFWarnFct nowarn = [&ignored]( const std::string& w )
      {
        ignored.push_back( w );
      };
      const auto r = NCC::findUniqueStructProvItems( doc, cfg.permissive,
                                                     nowarn );
      auto& fs = r.structureItems.formulaSum;
      if ( fs.has_value() && !NCC::isNull( fs.value() ) )
        res->formula = fs.value().text.to_string();
      auto& pv = r.provenanceItems;
      if ( res->formula.empty() && pv.has_value()
           && pv.value().codOriginalFormulaSum.has_value()
           && !NCC::isNull( pv.value().codOriginalFormulaSum.value() ) )
        res->formula = ( pv.value().codOriginalFormulaSum.value()
                         .text.trimmed().to_string() );
      res->cfg = std::move( cfg );
      return QueryImpl::addHandle( std::move( res ) );
    }

    void streamVals( std::ostream& os, const double* v, std::size_t n )
    {
      os << '[';
      for ( auto j : ncrange( n ) ) {
        if ( j )
          os << ',';
        streamJSON( os, v[j] );
      }
      os << ']';
    }

    void streamCrystal( std::ostream& os, const LoadedCIF& loaded )
    {
      const auto& spec = loaded.spec;
      os << "{\"setting\":";
      streamJSON( os, spec.setting.toString() );
      os << ",\"cell\":";
      const auto& c = spec.cell;
      streamJSONDictEntry( os, "a", c.a, JSONDictPos::FIRST );
      streamJSONDictEntry( os, "b", c.b );
      streamJSONDictEntry( os, "c", c.c );
      streamJSONDictEntry( os, "alpha", c.alpha );
      streamJSONDictEntry( os, "beta", c.beta );
      streamJSONDictEntry( os, "gamma", c.gamma, JSONDictPos::LAST );
      os << ",\"roles\":[";
      for ( auto ir : ncrange( spec.roles.size() ) ) {
        const auto& r = spec.roles[ir];
        os << ( ir ? ",{" : "{" ) << "\"composition\":[";
        for ( auto i : ncrange( r.composition.names.size() ) ) {
          os << ( i ? ",[" : "[" );
          streamJSON( os, r.composition.fractions[i] );
          os << ',';
          streamJSON( os, r.composition.names[i] );
          os << ']';
        }
        os << "],\"occupancy\":";
        streamJSON( os, r.occupancy );
        os << ",\"uiso\":";
        if ( r.displacement.has_value() )
          streamJSON( os, r.displacement.value().uiso );
        else
          os << "null";
        os << ",\"uiso_temperature\":";
        if ( r.displacement.has_value() )
          streamJSON( os, r.displacement.value().temperature.dbl() );
        else
          os << "null";
        os << ",\"sites\":[";
        for ( auto is : ncrange( r.sites.size() ) ) {
          const auto& st = r.sites[is];
          os << ( is ? ",{" : "{" ) << "\"position\":";
          const double xyz[] = { st.position[0], st.position[1],
                                 st.position[2] };
          streamVals( os, xyz, 3 );
          os << ",\"multiplicity\":" << st.multiplicity << ",\"uij\":";
          if ( st.uij.has_value() )
            streamVals( os, st.uij.value().data(), 6 );
          else
            os << "null";
          os << ",\"source_labels\":";
          streamJSON( os, st.sourceLabels );
          os << '}';
        }
        os << "]}";
      }
      os << "],\"metadata\":[";
      for ( auto i : ncrange( spec.sourceMetaData.size() ) ) {
        os << ( i ? ",[" : "[" );
        streamJSON( os, spec.sourceMetaData[i].first );
        os << ',';
        streamJSON( os, spec.sourceMetaData[i].second );
        os << ']';
      }
      os << "],\"description\":";
      streamJSON( os, NCC::describeSourceMetaData( spec.sourceMetaData ) );
      os << ",\"formula\":";
      streamJSON( os, loaded.formula );
      os << ",\"notices\":";
      streamJSON( os, spec.notices );
      os << ",\"warnings\":";
      streamJSON( os, spec.warnings );
      os << '}';
    }

    //NOTE: The output must be the internal state (__params) of an
    //NCMATComposerImpl in _ncmatimpl.py, exactly as made by its setters
    //(set_composition, set_dyninfo_msd, set_cellsg, set_atomsites,
    //add_comments, allow_fallback_dyninfo and update_atomdb), except that
    //JSON lists stand for both lists and tuples (cf. _composer_state in
    //_cifloadimpl.py). The cifcomposerstate test compares the two.
    void streamComposerState( std::ostream& os, const LoadedCIF& loaded )
    {
      const auto& spec = loaded.spec;
      const auto nroles = spec.roles.size();
      //Labels like cif_species_07, sorting as the roles:
      const auto width = std::to_string( nroles ? nroles - 1 : 0 ).size();
      VectS labels;
      for ( auto i : ncrange( nroles ) ) {
        auto n = std::to_string( i );
        labels.push_back( "cif_species_" + std::string( width - n.size(), '0' )
                          + n );
      }
      //Fractional coordinates in [0,1), as by _remap_fract_pos:
      auto remapPos = []( double x )
      {
        if ( -1.0 <= x && x < 0.0 )
          x += 1.0;
        if ( 1.0 <= x && x < 2.0 )
          x -= 1.0;
        return x == 1.0 ? 0.0 : x;
      };
      os << "{\"compositions\":{";
      for ( auto ir : ncrange( nroles ) ) {
        const auto& cp = spec.roles[ir].composition;
        if ( ir )
          os << ',';
        streamJSON( os, labels[ir] );
        os << ":[";
        for ( auto i : ncrange( cp.names.size() ) ) {
          os << ( i ? ",[" : "[" );
          streamJSON( os, cp.fractions[i] );
          os << ',';
          streamJSON( os, cp.names[i] );
          os << ']';
        }
        os << ']';
      }
      os << '}';
      bool first = true;
      for ( auto ir : ncrange( nroles ) ) {
        const auto& d = spec.roles[ir].displacement;
        if ( !d.has_value() )
          continue;
        os << ( first ? ",\"dyninfos\":{" : "," );
        first = false;
        streamJSON( os, labels[ir] );
        os << ":{\"ditype\":\"msd\",\"msd_value\":";
        streamJSON( os, d.value().uiso );
        os << ",\"msd_temperature\":";
        streamJSON( os, d.value().temperature.dbl() );
        os << ",\"comment\":null}";
      }
      if ( !first )
        os << '}';
      const auto& c = spec.cell;
      const auto setting = spec.setting.toString();
      os << ",\"cellsg\":";
      streamJSONDictEntry( os, "a", c.a, JSONDictPos::FIRST );
      streamJSONDictEntry( os, "b", c.b );
      streamJSONDictEntry( os, "c", c.c );
      streamJSONDictEntry( os, "alpha", c.alpha );
      streamJSONDictEntry( os, "beta", c.beta );
      streamJSONDictEntry( os, "gamma", c.gamma );
      streamJSONDictEntry( os, "spacegroup", spec.setting.number() );
      os << ",\"spacegroup_setting\":";
      if ( setting.find( ':' ) != std::string::npos )
        streamJSON( os, setting );
      else
        os << "null";
      os << "},\"atompos\":{\"pos\":null,\"sites\":[";
      bool anyUij = false;
      first = true;
      for ( auto ir : ncrange( nroles ) ) {
        for ( auto& st : spec.roles[ir].sites ) {
          os << ( first ? "[" : ",[" );
          first = false;
          streamJSON( os, labels[ir] );
          for ( auto k : ncrange( 3 ) ) {
            os << ',';
            streamJSON( os, remapPos( st.position[k] ) );
          }
          os << ']';
          anyUij = anyUij || st.uij.has_value();
        }
      }
      os << "],\"occumap\":{";
      first = true;
      for ( auto ir : ncrange( nroles ) ) {
        const double occu = spec.roles[ir].occupancy;
        if ( occu == 1.0 )
          continue;
        if ( !first )
          os << ',';
        first = false;
        streamJSON( os, labels[ir] );
        os << ':';
        streamJSON( os, occu );
      }
      os << '}';
      if ( anyUij ) {
        os << ",\"uij\":[";
        first = true;
        for ( auto& r : spec.roles ) {
          for ( auto& st : r.sites ) {
            if ( !first )
              os << ',';
            first = false;
            if ( st.uij.has_value() )
              streamVals( os, st.uij.value().data(), 6 );
            else
              os << "null";
          }
        }
        os << ']';
      }
      os << "},\"top_comments\":";
      streamJSON( os, NCC::headerSourceComments( spec ) );
      os << ",\"fallback_debye_temp\":";
      streamJSON( os, loaded.cfg.fallbackdt.dbl() );
      //Atom data lines as (label,data):
      std::vector<PairSS> atomdb;
      for ( auto& l : loaded.cfg.atomdata ) {
        const auto i = l.find( ' ' );
        nc_assert_always( i != std::string::npos );
        atomdb.emplace_back( l.substr( 0, i ), l.substr( i + 1 ) );
      }
      if ( !atomdb.empty() ) {
        os << ",\"atomdb\":{";
        for ( auto i : ncrange( atomdb.size() ) ) {
          if ( i )
            os << ',';
          streamJSON( os, atomdb[i].first );
          os << ':';
          streamJSON( os, atomdb[i].second );
        }
        os << '}';
      }
      os << '}';
    }

  }
}

void NC::CIFQuery::JSONQuery( std::ostream& os, const Query& query )
{
  auto invalid = [&query](const char * reason){
    std::ostringstream ss;
    ss << "Invalid cif query: ";
    streamJSON( ss, query );//trick: use streamJSON for easy format.
    if ( reason )
      ss<< " ("<<reason<<')';
    NCRYSTAL_THROW( BadInput, ss.str() );
  };
  constexpr auto sv_cif = StrView::make("cif");
  if ( query.size() < 2 || query.front() != sv_cif ) {
    invalid(nullptr);
    return;
  }
  const auto& key = query.at(1).trimmed();
  auto arg = [&query]( std::size_t i ) { return query.at(i+2); };
  const std::size_t nargs = static_cast<std::size_t>(query.size()-2);
  //Items of the last argument LIST, given as "RAWDATA",LIST from position i,
  //with LIST the items joined by "@" (e.g. "0.1(2)@-3"). Empty if absent:
  constexpr auto sv_rawdata = StrView::make("RAWDATA");
  constexpr auto sv_rawmode = StrView::make("RAWMODE");
  //Option argument i: "_"+VALUE, or empty for no value (the default of the
  //variable):
  auto optArg = [&arg,&invalid]( std::size_t i )
  {
    const auto a = arg(i);
    if ( a.empty() )
      return StrView();
    if ( a.front() != '_' )
      invalid( "option values must be \"_\"+VALUE, or empty for the"
               " default" );
    return a.substr( 1 );
  };
  auto rawList = [&arg,&invalid,nargs,sv_rawdata]( std::size_t i,
                                                    const char * usage )
  {
    if ( nargs == i )
      return StrView::SplitVect();
    if ( nargs != i + 2 || arg(i) != sv_rawdata || arg(i+1).empty() )
      invalid( usage );
    return arg(i+1).split( '@' );
  };

  constexpr auto sv_list = StrView::make("list");
  constexpr auto sv_numbers = StrView::make("numbers");
  constexpr auto sv_elements = StrView::make("elements");
  constexpr auto sv_load = StrView::make("load");
  constexpr auto sv_crystal = StrView::make("crystal");
  constexpr auto sv_composerstate = StrView::make("composerstate");
  constexpr auto sv_ncmatfile = StrView::make("ncmatfile");
  constexpr auto sv_uisotemp = StrView::make("uisotemperature");
  constexpr auto sv_tolerances = StrView::make("tolerances");
  constexpr auto sv_factoryncmat = StrView::make("factoryncmat");
  const auto& vars = CIF::cifFactVars();
  if ( key == sv_list ) {
    if ( nargs != 0 )
      invalid("no arguments should come after: [\"cif\",\"list\"]");
    os << "[\"numbers\", \"elements\", \"uisotemperature\","
      " \"tolerances\", \"load\", \"crystal\", \"composerstate\","
      " \"ncmatfile\", \"factoryncmat\"]";
  } else if ( key == sv_factoryncmat ) {
    //["cif","factoryncmat",CFGSTR]: the NCMAT text produced by the CIF
    //factory for a cfg-string with CIF data (cf. factoryNCMAT), as
    //{"text":..,"warnings":[..]} (warnings not emitted):
    if ( nargs != 1 )
      invalid( "correct usage: [\"cif\",\"factoryncmat\",CFGSTR]" );
    const MatCfg cfg( arg(0).to_string() );
    const auto r = CIF::factoryNCMAT( FactImpl::InfoRequest( cfg ) );
    streamJSONDictEntry( os, "text", r.text, JSONDictPos::FIRST );
    streamJSONDictEntry( os, "warnings", r.warnings, JSONDictPos::LAST );
  } else if ( key == sv_tolerances ) {
    //["cif","tolerances","RAWMODE",TOL_SYMPREC,TOL_UIJ,TOL_OCCU]: values of
    //the cfg variables cif.tol_symprec etc. ("_"+VALUE, or empty for the
    //default), as {"tol_symprec":X,"tol_uij":X,"tol_occu":X}:
    if ( nargs != 4 || arg(0) != sv_rawmode )
      invalid( "correct usage: [\"cif\",\"tolerances\",\"RAWMODE\","
               "TOL_SYMPREC,TOL_UIJ,TOL_OCCU] (\"_\"+VALUE, or empty for"
               " the default)" );
    CIF::CIFFactVars::RawValues rv;
    rv.tol_symprec = optArg( 1 );
    rv.tol_uij = optArg( 2 );
    rv.tol_occu = optArg( 3 );
    const auto cfg = vars.loadCfg( rv );
    streamJSONDictEntry( os, "tol_symprec", cfg.tol_symprec,
                         JSONDictPos::FIRST );
    streamJSONDictEntry( os, "tol_uij", cfg.tol_uij );
    streamJSONDictEntry( os, "tol_occu", cfg.tol_occu, JSONDictPos::LAST );
  } else if ( key == sv_numbers ) {
    //["cif","numbers","RAWDATA",LIST]: printed CIF numbers (e.g.
    //"0.0283(4)") as [[value,rounding error],...], with null for strings
    //which are not numbers (cf. parseCIFNumber):
    const auto items = rawList( 0, "correct usage: [\"cif\",\"numbers\","
                                "\"RAWDATA\",LIST]" );
    os << '[';
    for ( auto i : ncrange( items.size() ) ) {
      if ( i )
        os << ',';
      const auto x = parseCIFNumber( items[i] );
      if ( !x.has_value() ) {
        os << "null";
        continue;
      }
      os << '[';
      streamJSON( os, x.value().value );
      os << ',';
      streamJSON( os, x.value().roundingError );
      os << ']';
    }
    os << ']';
  } else if ( key == sv_elements ) {
    //["cif","elements","typesymbol","RAWDATA",LIST] and ["cif","elements",
    //"label","RAWDATA",FORMULA,"RAWDATA",LIST]: elements (or isotopes) of CIF
    //atom type symbols, or of site labels checked against a chemical formula,
    //as [[Z,A],...] (A=0 for elements), with null where not recognised (cf.
    //elementFromCIFTypeSymbol and elementFromCIFLabel):
    const auto usage = "correct usage: [\"cif\",\"elements\",\"typesymbol\","
      "\"RAWDATA\",LIST] or [\"cif\",\"elements\",\"label\",\"RAWDATA\","
      "FORMULA,\"RAWDATA\",LIST]";
    const bool fromlabel = ( nargs >= 3 && arg(0) == "label"
                             && arg(1) == sv_rawdata );
    if ( !fromlabel && !( nargs >= 1 && arg(0) == "typesymbol" ) )
      invalid( usage );
    const auto items = rawList( fromlabel ? 3 : 1, usage );
    os << '[';
    for ( auto i : ncrange( items.size() ) ) {
      if ( i )
        os << ',';
      const auto e = ( fromlabel ? elementFromCIFLabel( items[i], arg(2) )
                       : elementFromCIFTypeSymbol( items[i] ) );
      if ( e.has_value() )
        os << '[' << e.value().Z << ',' << e.value().A << ']';
      else
        os << "null";
    }
    os << ']';
  } else if ( key == sv_uisotemp ) {
    //["cif","uisotemperature",PERMISSIVE,CHOSEN,AMBIENT,MEASUREMENT]: the
    //temperature associated with the Uiso values of CIF data (cf.
    //resolveUisoTemperature), with PERMISSIVE "strict" or "permissive", CHOSEN
    //"none" or a temperature (K), and the printed values of
    //_diffrn_ambient_temperature and _cell_measurement_temperature each
    //"none" (absent) or "RAWDATA",TEXT. Result: {"temperature":T,
    //"comment":..,"is_warning":b,"warnings":[..]}:
    const auto usage = "correct usage: [\"cif\",\"uisotemperature\","
      "PERMISSIVE,CHOSEN,AMBIENT,MEASUREMENT], with PERMISSIVE \"strict\" or"
      " \"permissive\", CHOSEN \"none\" or a temperature, and AMBIENT and"
      " MEASUREMENT each \"none\" or \"RAWDATA\",TEXT";
    if ( nargs < 4 || ( arg(0) != "strict" && arg(0) != "permissive" ) )
      invalid( usage );
    Optional<double> chosen;
    if ( arg(1) != "none" ) {
      chosen = arg(1).toDbl();
      if ( !chosen.has_value() )
        invalid( usage );
    }
    StrView fields[2];
    std::size_t i = 2;
    for ( auto& fv : fields ) {
      if ( i < nargs && arg(i) == "none" ) {
        ++i;
      } else if ( i + 1 < nargs && arg(i) == sv_rawdata ) {
        fv = arg(i+1);
        i += 2;
      } else {
        invalid( usage );
      }
    }
    if ( i != nargs )
      invalid( usage );
    std::vector<std::string> warnings;
    const auto r = NCC::resolveUisoTemperature(
      fields[0], fields[1], chosen,
      ( arg(0) == "permissive" ? NCC::CIFPermissive::YES
        : NCC::CIFPermissive::NO ),
      [&warnings]( const std::string& w ) { warnings.push_back( w ); } );
    os << "{\"temperature\":";
    streamJSON( os, r.temperature );
    os << ",\"comment\":";
    streamJSON( os, r.comment );
    os << ",\"is_warning\":" << ( r.isWarning ? "true" : "false" )
       << ",\"warnings\":";
    streamJSON( os, warnings );
    os << '}';
  } else if ( key == sv_load ) {
    //["cif","load",QUIET,DATABASE_ID,PERMISSIVE,NOMERGE,"RAWMODE",REFINER,
    //SPACEGROUP,TOL_SYMPREC,TOL_UIJ,TOL_OCCU,REMAP,UISOTEMP,ATOMDATA,
    //FALLBACKDT,NAME,TEXT]: loads the crystal of CIF data TEXT (cf.
    //loadCrystal), kept as a query handle for the "crystal", "composerstate"
    //and "ncmatfile" keys. QUIET, PERMISSIVE and NOMERGE are "0" or "1",
    //DATABASE_ID is e.g. "codid::9008460" or empty, the others before NAME
    //are values of the cfg variables cif.refiner etc. ("_"+VALUE, or empty
    //for the default), and NAME is the name of the data (may be empty).
    //Result: {"handle":ID,"warnings":[..]} (warnings not emitted).
    const char * usagestr
      = ( "correct usage: [\"cif\",\"load\",QUIET,DATABASE_ID,PERMISSIVE,"
          "NOMERGE,\"RAWMODE\",REFINER,SPACEGROUP,TOL_SYMPREC,TOL_UIJ,"
          "TOL_OCCU,REMAP,UISOTEMP,ATOMDATA,FALLBACKDT,NAME,TEXT], with QUIET,"
          " PERMISSIVE and NOMERGE \"0\" or \"1\" and the options"
          " \"_\"+VALUE, or empty for the default" );
    auto is01 = [&arg]( std::size_t i ) { return arg(i)=="0" || arg(i)=="1"; };
    if ( nargs != 16 || !is01( 0 ) || !is01( 2 ) || !is01( 3 )
         || arg(4) != sv_rawmode )
      invalid( usagestr );
    CIF::CIFFactVars::RawValues rv;
    rv.permissive = arg( 2 );
    rv.nomerge = arg( 3 );
    rv.refiner = optArg( 5 );
    rv.spacegroup = optArg( 6 );
    rv.tol_symprec = optArg( 7 );
    rv.tol_uij = optArg( 8 );
    rv.tol_occu = optArg( 9 );
    rv.remap = optArg( 10 );
    rv.uisotemp = optArg( 11 );
    rv.atomdata = optArg( 12 );
    rv.fallbackdt = optArg( 13 );
    auto cfg = vars.loadCfg( rv );
    cfg.quiet = ( arg(0) == "1" );
    cfg.database_id = arg(1).trimmed().to_string();
    const auto id = loadCIF( arg( 14 ), arg( 15 ), std::move( cfg ) );
    const auto& loaded = *QueryImpl::getHandle<LoadedCIF>( id );
    os << "{\"handle\":";
    streamJSON( os, id );
    os << ",\"warnings\":";
    streamJSON( os, loaded.spec.warnings );
    os << '}';
  } else if ( isOneOf( key, sv_crystal, sv_composerstate, sv_ncmatfile ) ) {
    //["cif","crystal",ID]: the crystal of query handle ID (cf. "load") as
    //{"setting","cell","roles" (each with "composition", "occupancy",
    //"uiso", "uiso_temperature" and "sites", each with "position",
    //"multiplicity", "uij" and "source_labels"), "metadata","description"
    //(lines),"formula","notices","warnings"}.
    //
    //["cif","composerstate",ID]: the internal state of an NCMATComposerImpl
    //(Python) of the crystal.
    //
    //["cif","ncmatfile",ID]: the NCMAT text of the crystal (cf. writeNCMAT)
    //and a file name for it, as {"text","filename"}.
    if ( nargs != 1 )
      invalid( "correct usage: [\"cif\",KEY,ID] with KEY \"crystal\","
               " \"composerstate\" or \"ncmatfile\" and ID a query handle of"
               " CIF data loaded with the \"load\" key" );
    const auto loaded = QueryImpl::getHandle<LoadedCIF>( arg(0) );
    if ( key == sv_crystal ) {
      streamCrystal( os, *loaded );
    } else if ( key == sv_composerstate ) {
      streamComposerState( os, *loaded );
    } else {
      streamJSONDictEntry( os, "text",
                           NCC::writeNCMAT( loaded->spec, loaded->cfg ),
                           JSONDictPos::FIRST );
      streamJSONDictEntry( os, "filename",
                           NCC::suggestNCMATFileName( loaded->spec ),
                           JSONDictPos::LAST );
    }
  } else {
    invalid("unknown key");
  }
}
