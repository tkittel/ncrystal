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
#include "NCrystal/internal/cif/NCCIFUtils.hh"
#include "NCrystal/internal/cif/NCCIFItems.hh"
#include "NCrystal/internal/cif/NCCIFSetting.hh"
#include "NCrystal/internal/cif/NCCIFSites.hh"
#include "NCrystal/internal/cif/NCCIFLoad.hh"
#include "NCrystal/internal/cif/NCCIFToNCMAT.hh"
#include "NCrystal/internal/cif/NCCIFTemperature.hh"
#include "NCrystal/internal/cif/NCNCMATUtils.hh"
#include "NCrystal/factories/NCFactImpl.hh"
#include "NCrystal/internal/utils/NCString.hh"

namespace NC = NCrystal;

namespace NCRYSTAL_NAMESPACE {
  namespace {

    namespace NCC = CIF;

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
  constexpr auto sv_crystal = StrView::make("crystal");
  constexpr auto sv_ncmat = StrView::make("ncmat");
  constexpr auto sv_uisotemp = StrView::make("uisotemperature");
  if ( key == sv_list ) {
    if ( nargs != 0 )
      invalid("no arguments should come after: [\"cif\",\"list\"]");
    os << "[\"numbers\", \"elements\", \"uisotemperature\","
      " \"crystal\", \"ncmat\"]";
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
  } else if ( key == sv_crystal || key == sv_ncmat ) {
    //["cif","ncmat",QUIET,PERMISSIVE,OPTION...,SRC]: NCMAT text (as a JSON
    //string) of the crystal of CIF data (cf. writeNCMAT), with the options as
    //below and the additional keys fallback_debye_temp (K) and atomdata
    //(repeatable, e.g. "Si 28.09u 4.1491fm 0.004b 0.171b").
    //
    //["cif","crystal",QUIET,PERMISSIVE,OPTION...,SRC]: the crystal of CIF
    //data (cf. loadCrystal). QUIET is "0" or "1", PERMISSIVE is "strict" or
    //"permissive", OPTIONs are KEY=VALUE, optionally after "RAWDATA" (keys
    //override_spacegroup, refiner (a name), tol_symprec, tol_uij, tol_occu,
    //allow_merge (0 or 1), remap (repeatable, e.g. "Cs is 0.75 Rb 0.25 K"),
    //uiso_temperature (K) and database_id), and SRC a TextData name or
    //"RAWDATA",NAME,"RAWDATA",TEXT.
    //Result: {"setting","cell","roles" (each with "composition", "occupancy",
    //"uiso", "uiso_temperature" and "sites", each with "position",
    //"multiplicity", "uij" and "source_labels"),
    //"metadata","description" (lines),"formula","notices","warnings" (not
    //emitted)}:
    const bool toNCMAT = ( key == sv_ncmat );
    const std::string usagestr
      = ( "correct usage: [\"cif\",\"" + key.to_string() + "\",QUIET,"
          "PERMISSIVE,OPTION...,NAME] or [\"cif\",\"" + key.to_string()
          + "\",QUIET,PERMISSIVE,OPTION...,\"RAWDATA\",NAME,\"RAWDATA\","
          "TEXT], with QUIET \"0\" or \"1\", PERMISSIVE \"strict\" or"
          " \"permissive\" and OPTIONs"
          " override_spacegroup=SG, refiner=R, tol_symprec=X, tol_uij=X,"
          " tol_occu=X, allow_merge=0|1, remap=R, uiso_temperature=T"
          + std::string( toNCMAT ? ", database_id=ID, fallback_debye_temp=T"
                         " or atomdata=LINE" : " or database_id=ID" ) );
    const char * usage = usagestr.c_str();
    if ( nargs < 3 || ( arg(0) != "0" && arg(0) != "1" )
         || ( arg(1) != "strict" && arg(1) != "permissive" ) )
      invalid( usage );
    const bool raw = ( nargs >= 6 && arg(nargs-4) == sv_rawdata
                       && arg(nargs-2) == sv_rawdata );
    const std::size_t nopts = nargs - ( raw ? 6 : 3 );
    if ( !raw && arg(nargs-1) == sv_rawdata )
      invalid( usage );
    NCC::CIFLoadCfg cfg;
    NCC::NCMATWriteCfg wcfg;
    cfg.quiet = ( arg(0) == "1" );
    cfg.permissive = ( arg(1) == "permissive" ? NCC::CIFPermissive::YES
                       : NCC::CIFPermissive::NO );
    auto posDbl = [&invalid,&usage]( StrView s, bool allowZero )
    {
      auto v = s.toDbl();
      if ( !v.has_value() || !std::isfinite( v.value() )
           || !( allowZero ? v.value() >= 0.0 : v.value() > 0.0 ) )
        invalid( usage );
      return v.value();
    };
    for ( std::size_t i = 0; i < nopts; ++i ) {
      if ( arg( 2 + i ) == sv_rawdata && i + 1 < nopts )
        ++i;
      const auto o = arg( 2 + i );
      const auto ieq = o.find('=');
      if ( ieq == o.npos )
        invalid( usage );
      const auto k = o.substr( 0, ieq );
      const auto v = o.substr( ieq + 1 );
      if ( k == "override_spacegroup" && !v.empty() ) {
        cfg.spacegroup = v.to_string();
      } else if ( k == "refiner" && !v.empty() ) {
        cfg.refiner = v.to_string();
      } else if ( k == "tol_symprec" ) {
        cfg.tol_symprec = posDbl( v, true );
      } else if ( k == "tol_uij" ) {
        cfg.tol_uij = posDbl( v, false );
      } else if ( k == "tol_occu" ) {
        cfg.tol_occu = posDbl( v, false );
      } else if ( k == "allow_merge" && ( v == "0" || v == "1" ) ) {
        cfg.nomerge = ( v == "0" );
      } else if ( k == "remap" ) {
        auto pc = NCMATUtils::parseAtomComposition( v );
        if ( !pc.name.has_value() )
          invalid( usage );
        cfg.remap.emplace_back( std::move( pc.name.value() ),
                                std::move( pc.composition ) );
      } else if ( k == "uiso_temperature" ) {
        cfg.uisotemp = Temperature{ posDbl( v, false ) };
      } else if ( k == "database_id" && !v.empty() ) {
        cfg.database_id = v.to_string();
      } else if ( toNCMAT && k == "fallback_debye_temp" ) {
        wcfg.fallbackdt = Temperature{ posDbl( v, false ) };
      } else if ( toNCMAT && k == "atomdata" && !v.empty() ) {
        wcfg.atomdata.push_back( v.to_string() );
      } else {
        invalid( usage );
      }
    }
    const auto src = [&arg,nopts]( std::size_t i ) { return arg(2+nopts+i); };
    const std::string rawname = ( raw && !src(1).empty() ? src(1).to_string()
                                  : std::string( "raw CIF data" ) );
    auto td = ( raw
                ? makeSO<const TextData>( RawStrData( src(3).to_string() ),
                                          TextData::DataType{ "cif" },
                                          DataSourceName( rawname ) )
                : FactImpl::createTextData(
                  TextDataPath( src(0).to_string() ) ) );
    const auto doc = NCC::Document::parse( std::move( td ),
                                           NCC::CIFParseLenient::YES );
    auto spec = NCC::loadCrystal( doc, cfg );
    if ( raw && src(1).empty() ) {
      //No name (not "raw CIF data", which is for messages):
      NCC::SourceMetaData md;
      for ( auto& e : spec.sourceMetaData )
        if ( e.first != "name" )
          md.push_back( std::move( e ) );
      spec.sourceMetaData = std::move( md );
    }
    if ( toNCMAT ) {
      streamJSON( os, NCC::writeNCMAT( spec, wcfg ) );
      return;
    }
    //Formula of the data (for the formula check of the Python module):
    std::string formula;
    {
      VectS ignored;
      const NCC::CIFWarnFct nowarn = [&ignored]( const std::string& w )
      {
        ignored.push_back( w );
      };
      const auto r = NCC::findUniqueStructProvItems( doc, cfg.permissive,
                                                     nowarn );
      auto& fs = r.structureItems.formulaSum;
      if ( fs.has_value() && !NCC::isNull( fs.value() ) )
        formula = fs.value().text.to_string();
      auto& pv = r.provenanceItems;
      if ( formula.empty() && pv.has_value()
           && pv.value().codOriginalFormulaSum.has_value()
           && !NCC::isNull( pv.value().codOriginalFormulaSum.value() ) )
        formula = ( pv.value().codOriginalFormulaSum.value()
                    .text.trimmed().to_string() );
    }
    auto streamVals = [&os]( const double* v, std::size_t n )
    {
      os << '[';
      for ( auto j : ncrange( n ) ) {
        if ( j )
          os << ',';
        streamJSON( os, v[j] );
      }
      os << ']';
    };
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
        const auto& s = r.sites[is];
        os << ( is ? ",{" : "{" ) << "\"position\":";
        const double xyz[] = { s.position[0], s.position[1], s.position[2] };
        streamVals( xyz, 3 );
        os << ",\"multiplicity\":" << s.multiplicity << ",\"uij\":";
        if ( s.uij.has_value() )
          streamVals( s.uij.value().data(), 6 );
        else
          os << "null";
        os << ",\"source_labels\":";
        streamJSON( os, s.sourceLabels );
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
    streamJSON( os, formula );
    os << ",\"notices\":";
    streamJSON( os, spec.notices );
    os << ",\"warnings\":";
    streamJSON( os, spec.warnings );
    os << '}';
  } else {
    invalid("unknown key");
  }
}
