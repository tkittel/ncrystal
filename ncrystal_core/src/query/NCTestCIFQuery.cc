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

#include "NCTestCIFQuery.hh"
#include "NCrystal/internal/cif_fact/NCCIFFact.hh"
#include "NCrystal/internal/cif/NCCIFUtils.hh"
#include "NCrystal/internal/cif/NCCIFItems.hh"
#include "NCrystal/internal/cif/NCCIFSetting.hh"
#include "NCrystal/internal/cif/NCCIFSites.hh"
#include "NCrystal/internal/utils/NCString.hh"

namespace NC = NCrystal;

namespace NCRYSTAL_NAMESPACE {
  namespace {
    namespace NCC = CIF;

    //A value as [text,line], or null for "?" and ".":
    void streamValue( std::ostream& os, const NCC::Value& v )
    {
      if ( NCC::isNull( v ) ) {
        os << "null";
        return;
      }
      os << '[';
      streamJSON( os, v.text );
      os << ',' << v.line << ']';
    }

    //Values (all, or the rows not in skip, which is sorted) as a list:
    template<class TValues>
    void streamValues( std::ostream& os, const TValues& v,
                       const std::vector<std::uint32_t>& skip = {} )
    {
      os << '[';
      bool first = true;
      auto itSkip = skip.begin();
      for ( auto i : ncrange( v.size() ) ) {
        if ( itSkip != skip.end() && *itSkip == i ) {
          ++itSkip;
          continue;
        }
        if ( !first )
          os << ',';
        first = false;
        streamValue( os, v[i] );
      }
      os << ']';
    }

    //Entry "tag":value of a dict (with a leading comma unless first):
    void streamKey( std::ostream& os, StrView key, bool& first )
    {
      if ( !first )
        os << ',';
      first = false;
      streamJSON( os, key );
      os << ':';
    }

    template<class T>
    void streamAlternatives( std::ostream& os, const T& alts )
    {
      os << '[';
      bool first = true;
      for ( auto& a : alts ) {
        if ( !first )
          os << ',';
        first = false;
        os << "{\"tag\":";
        streamJSON( os, a.tag );
        os << ",\"value\":";
        streamValue( os, a.value );
        os << '}';
      }
      os << ']';
    }

    //Items of a structure block under their CIF tags: single items as
    //"_tag":value (cell angles absent from the data have line 0), the site
    //and aniso columns as "_tag":[values] in "atom_site" and "atom_site_aniso"
    //(with "form" "U" or "B", without skipped rows), and "symmetry" with an
    //entry per tag present (current tag first). Absent items are omitted:
    void streamStructure( std::ostream& os, const NCC::StructureItems& s )
    {
      constexpr const char* cellTags[] = {
        "_cell_length_a", "_cell_length_b", "_cell_length_c",
        "_cell_angle_alpha", "_cell_angle_beta", "_cell_angle_gamma" };
      os << '{';
      bool first = true;
      for ( auto i : ncrange( 6 ) ) {
        streamKey( os, cellTags[i], first );
        streamValue( os, s.cell[i] );
      }

      streamKey( os, "atom_site", first );
      {
        const auto& t = s.sites;
        const std::pair<const char*,const NCC::ValueColumn*> cols[] = {
          { "_atom_site_label", &t.label },
          { "_atom_site_fract_x", &t.fractX },
          { "_atom_site_fract_y", &t.fractY },
          { "_atom_site_fract_z", &t.fractZ },
          { "_atom_site_type_symbol", &t.typeSymbol },
          { "_atom_site_U_iso_or_equiv", &t.uIsoOrEquiv },
          { "_atom_site_B_iso_or_equiv", &t.bIsoOrEquiv },
          { "_atom_site_occupancy", &t.occupancy } };
        os << '{';
        bool f2 = true;
        for ( auto& c : cols ) {
          if ( c.second->empty() )
            continue;
          streamKey( os, c.first, f2 );
          streamValues( os, *c.second );
        }
        os << '}';
      }

      if ( s.aniso.has_value() ) {
        const auto& a = s.aniso.value();
        const bool isU = ( a.form == NCC::StructureItems::AnisoForm::U );
        constexpr const char* ij[] = { "11", "22", "33", "12", "13", "23" };
        streamKey( os, "atom_site_aniso", first );
        os << "{\"form\":" << ( isU ? "\"U\"" : "\"B\"" )
           << ",\"_atom_site_aniso_label\":";
        streamValues( os, a.label, a.skippedRows );
        for ( auto i : ncrange( 6 ) ) {
          os << ",\"_atom_site_aniso_" << ( isU ? 'U' : 'B' ) << '_' << ij[i]
             << "\":";
          streamValues( os, a.components[i], a.skippedRows );
        }
        os << '}';
      }

      streamKey( os, "symmetry", first );
      os << "{\"operations\":[";
      {
        bool f2 = true;
        for ( auto& o : s.operations ) {
          if ( !f2 )
            os << ',';
          f2 = false;
          os << "{\"tag\":";
          streamJSON( os, o.tag );
          os << ",\"values\":";
          streamValues( os, o.values );
          os << '}';
        }
      }
      os << "],\"hm\":";
      streamAlternatives( os, s.hmSymbol );
      os << ",\"hall\":";
      streamAlternatives( os, s.hallSymbol );
      os << ",\"number\":";
      streamAlternatives( os, s.itNumber );
      os << '}';

      auto optional = [&os,&first]( const char* key,
                                    const Optional<NCC::Value>& v )
      {
        if ( !v.has_value() )
          return;
        streamKey( os, key, first );
        streamValue( os, v.value() );
      };
      optional( "_chemical_formula_sum", s.formulaSum );
      if ( !s.atomTypeNumberInCell.empty() ) {
        streamKey( os, "_atom_type_number_in_cell", first );
        streamValues( os, s.atomTypeNumberInCell );
      }
      if ( !s.temperatures.empty() ) {
        streamKey( os, "temperatures", first );
        os << '[';
        for ( auto i : ncrange( s.temperatures.size() ) ) {
          os << ( i ? ",{\"tag\":" : "{\"tag\":" );
          streamJSON( os, s.temperatures[i].tag );
          os << ",\"values\":";
          streamValues( os, s.temperatures[i].values );
          os << '}';
        }
        os << ']';
      }
      os << '}';
    }

    void streamDoubles( std::ostream& os, const double* v, std::size_t n )
    {
      os << '[';
      for ( auto i : ncrange( n ) ) {
        if ( i )
          os << ',';
        streamJSON( os, v[i] );
      }
      os << ']';
    }

    //Atoms (cf. CIFAtom) as [{"labels","composition":[[fraction,marker],..],
    //"occupancy","uiso","uij","positions","uijs","split"},..], with null for
    //absent displacements, and "split" null or {"positions","distance"}:
    void streamAtoms( std::ostream& os, const std::vector<NCC::CIFAtom>& atoms )
    {
      os << '[';
      for ( auto ia : ncrange( atoms.size() ) ) {
        const auto& a = atoms[ia];
        if ( ia )
          os << ',';
        os << "{\"labels\":";
        streamJSON( os, a.labels );
        os << ",\"composition\":[";
        for ( auto i : ncrange( a.composition.names.size() ) ) {
          os << ( i ? ",[" : "[" );
          streamJSON( os, a.composition.fractions[i] );
          os << ',';
          streamJSON( os, a.composition.names[i] );
          os << ']';
        }
        os << "],\"occupancy\":";
        streamJSON( os, a.occupancy );
        os << ",\"uiso\":";
        if ( a.uiso.has_value() )
          streamJSON( os, a.uiso.value() );
        else
          os << "null";
        os << ",\"uij\":";
        if ( a.uij.has_value() )
          streamDoubles( os, a.uij.value().data(), 6 );
        else
          os << "null";
        os << ",\"positions\":[";
        for ( auto i : ncrange( a.positions.size() ) ) {
          if ( i )
            os << ',';
          const double p[3] = { a.positions[i].x(), a.positions[i].y(),
                                a.positions[i].z() };
          streamDoubles( os, p, 3 );
        }
        os << "],\"uijs\":";
        if ( a.uijs.empty() ) {
          os << "null";
        } else {
          os << '[';
          for ( auto i : ncrange( a.uijs.size() ) ) {
            if ( i )
              os << ',';
            streamDoubles( os, a.uijs[i].data(), 6 );
          }
          os << ']';
        }
        os << ",\"split\":";
        if ( a.splitPositions )
        {
          os << "{\"positions\":" << a.splitPositions << ",\"distance\":";
          streamJSON( os, a.splitDistance );
          os << '}';
        }
        else
          os << "null";
        os << '}';
      }
      os << ']';
    }

    //Provenance items under their CIF tags (as for streamStructure):
    void streamProvenance( std::ostream& os, const NCC::ProvenanceItems& p )
    {
      os << '{';
      bool first = true;
      auto tagged = [&os,&first]( const Optional<NCC::TaggedValue>& v )
      {
        if ( !v.has_value() )
          return;
        streamKey( os, v.value().tag, first );
        streamValue( os, v.value().value );
      };
      auto optional = [&os,&first]( const char* key,
                                    const Optional<NCC::Value>& v )
      {
        if ( !v.has_value() )
          return;
        streamKey( os, key, first );
        streamValue( os, v.value() );
      };
      tagged( p.title );
      if ( p.authors.has_value() ) {
        streamKey( os, p.authors.value().tag, first );
        streamValues( os, p.authors.value().values );
      }
      tagged( p.journal );
      tagged( p.year );
      tagged( p.doi );
      optional( "_cod_database_code", p.codDatabaseCode );
      optional( "_[local]_ncrystal_mp_database_code", p.mpDatabaseCode );
      optional( "_audit_creation_method", p.auditCreationMethod );
      optional( "_audit_creation_date", p.auditCreationDate );
      if ( !p.auditAuthors.empty() ) {
        streamKey( os, "_audit_author_name", first );
        streamValues( os, p.auditAuthors );
      }
      optional( "_cod_original_formula_sum", p.codOriginalFormulaSum );
      os << '}';
    }
  }
}

void NC::TestQuery::cifStructureQuery( std::ostream& os, const Query& query )
{
  //["test","cifstructure",MISFIT,PERMISSIVE,"RAWMODE",SPACEGROUP,TOL_UIJ,
  //TOL_SYMPREC,NAME,TEXT]: the CIF data TEXT as read by
  //findUniqueStructProvItems, chooseSetting, snapCell and getAtoms (i.e.
  //before grouping and refinement), for tests. MISFIT is "1" to allow a unit
  //cell not fitting the space group (or "0"), PERMISSIVE is "0" or "1", the
  //others before NAME are values of the cfg variables cif.spacegroup etc.
  //("_"+VALUE, or empty for the default), and NAME is the name of the data
  //(may be empty). Result:
  //{"block","block_line","structure","provenance"|null,"provenance_block"|
  //null,"spacegroup_setting","cell" (null if it does not fit),"atoms",
  //"warnings" (not emitted)}:
  auto invalid = [&query]( const char * reason )
  {
    std::ostringstream ss;
    ss << "Invalid test query: ";
    streamJSON( ss, query );
    if ( reason )
      ss << " (" << reason << ')';
    NCRYSTAL_THROW( BadInput, ss.str() );
  };
  nc_assert_always( query.size() >= 2 );
  auto arg = [&query]( std::size_t i ) { return query.at(i+2); };
  const std::size_t nargs = static_cast<std::size_t>(query.size()-2);
  const auto usage = "correct usage: [\"test\",\"cifstructure\",MISFIT,"
    "PERMISSIVE,\"RAWMODE\",SPACEGROUP,TOL_UIJ,TOL_SYMPREC,NAME,TEXT], with"
    " MISFIT and PERMISSIVE \"0\" or \"1\" and the options \"_\"+VALUE, or"
    " empty for the default";
  if ( nargs != 8 || ( arg(0) != "0" && arg(0) != "1" )
       || ( arg(1) != "0" && arg(1) != "1" )
       || arg(2) != StrView::make("RAWMODE") )
    invalid( usage );
  const bool allowMisfit = ( arg(0) == "1" );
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
  CIF::CIFFactVars::RawValues rv;
  rv.permissive = arg( 1 );
  rv.spacegroup = optArg( 3 );
  rv.tol_uij = optArg( 4 );
  rv.tol_symprec = optArg( 5 );
  const auto cfg = CIF::cifFactVars().loadCfg( rv );
  const auto perm = cfg.permissive;
  const StrView overrideSG = ( cfg.spacegroup.empty()
                               ? StrView( NullOpt )
                               : StrView( cfg.spacegroup ) );
  const std::string name = ( arg(6).empty() ? std::string( "raw CIF data" )
                             : arg(6).to_string() );
  auto td = makeSO<const TextData>( RawStrData( arg(7).to_string() ),
                                    TextData::DataType{ "cif" },
                                    DataSourceName( name ) );
  const auto doc = NCC::Document::parse( std::move( td ),
                                         NCC::CIFParseLenient::YES );
  std::vector<std::string> warnings;
  const NCC::CIFWarnFct warnfct = [&warnings]( const std::string& w )
  {
    warnings.push_back( w );
  };
  const auto r = NCC::findUniqueStructProvItems( doc, perm, warnfct );
  const auto chosen = NCC::chooseSetting( doc, r.structureItems, perm,
                                          overrideSG, warnfct );
  const auto& setting = chosen.setting;
  const auto snapped = NCC::snapCell( doc, r.structureItems, setting );
  if ( !snapped.cell.has_value() && !allowMisfit )
    NCRYSTAL_THROW2( BadInput, "Unit cell not compatible with the space"
                     " group of the CIF data: "
                     << snapped.errorMsg.value() );
  //(no higher symmetry is looked for if the setting was given):
  const auto res = NCC::getAtoms( doc, r.structureItems, chosen, perm,
                                  cfg.tol_uij, cfg.tol_occu,
                                  ( overrideSG.has_value() ? 0.0
                                    : cfg.tol_symprec ),
                                  warnfct );
  const auto& atoms = res.atoms;
  //(the cell in the final setting, if getAtoms adopted a higher symmetry):
  const auto snappedFinal = NCC::snapCell( doc, r.structureItems,
                                           res.setting );
  const auto& cell = snappedFinal.cell;
  const auto b = r.structureItems.block( doc );
  os << "{\"block\":";
  streamJSON( os, b.name() );
  os << ",\"block_line\":" << b.line() << ",\"structure\":";
  streamStructure( os, r.structureItems );
  os << ",\"provenance\":";
  Optional<NCC::BlockView> other;
  if ( r.provenanceItems.has_value() ) {
    streamProvenance( os, r.provenanceItems.value() );
    other = r.provenanceItems.value().otherBlock( doc );
  } else {
    os << "null";
  }
  os << ",\"provenance_block\":";
  if ( other.has_value() )
    streamJSON( os, other.value().name() );
  else
    os << "null";
  os << ",\"spacegroup_setting\":";
  streamJSON( os, res.setting.toString() );
  os << ",\"cell\":";
  if ( cell.has_value() ) {
    const auto& c = cell.value();
    streamJSONDictEntry( os, "a", c.a, JSONDictPos::FIRST );
    streamJSONDictEntry( os, "b", c.b );
    streamJSONDictEntry( os, "c", c.c );
    streamJSONDictEntry( os, "alpha", c.alpha );
    streamJSONDictEntry( os, "beta", c.beta );
    streamJSONDictEntry( os, "gamma", c.gamma, JSONDictPos::LAST );
  } else {
    os << "null";
  }
  os << ",\"atoms\":";
  streamAtoms( os, atoms );
  os << ",\"warnings\":";
  streamJSON( os, warnings );
  os << '}';
}
