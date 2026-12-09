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

#include "NCrystal/internal/cif/NCCIFSetting.hh"
#include "NCrystal/internal/cif/NCCIFUtils.hh"
#include "NCrystal/internal/sgsym/NCSGIdentify.hh"
#include "NCrystal/internal/sgsym/NCSGSymmetry.hh"

namespace NC = NCrystal;
namespace NCC = NCrystal::CIF;

namespace NCRYSTAL_NAMESPACE {
  namespace CIF {
    namespace {

      //The first value which is not "?" or ".", or a StrView without value:
      StrView firstValue( const SmallVector<TaggedValue,2>& alternatives )
      {
        for ( auto& a : alternatives )
          if ( !isNull( a.value ) )
            return a.value.text;
        return StrView();
      }

      std::string listSettings( const std::vector<SpaceGroup>& v )
      {
        std::string res;
        for ( auto& e : v )
          res += ( res.empty() ? "" : ", " ) + e.toString();
        return res;
      }

      bool cellFits( const SpaceGroup& sg, const Document& doc,
                     const StructureItems& s )
      {
        return snapCell( doc, s, sg ).cell.has_value();
      }

      //The one of the candidate settings which the cell fits (what describes
      //their source, empty if none, and override is the value of the
      //spacegroup option if they are from it):
      SpaceGroup resolve( const std::vector<SpaceGroup>& settings,
                          const Document& doc, const StructureItems& s,
                          const std::string& what,
                          const std::string& override = {} )
      {
        if ( settings.empty() )
          NCRYSTAL_THROW2( BadInput, "Could not determine space group from CIF"
                           << ( what.empty() ? std::string( " data" )
                                : " data (" + what + " not recognised)" ) );
        if ( settings.size() == 1 )
          return settings.front();
        std::vector<SpaceGroup> fit;
        for ( auto& e : settings )
          if ( cellFits( e, doc, s ) )
            fit.push_back( e );
        if ( fit.size() == 1 )
          return fit.front();
        if ( fit.empty() )
          NCRYSTAL_THROW2( BadInput, "The unit cell does not fit any of the"
                           " settings of the " << what << " ("
                           << listSettings( settings ) << ")" );
        //E.g. "both "146:h" and "146:r" fit", or ""A", "B", and "C" all fit":
        std::string fits = ( fit.size() == 2 ? "both " : "" );
        for ( auto i : ncrange( fit.size() ) ) {
          if ( i )
            fits += ( fit.size() == 2 ? " and "
                      : ( i + 1 == fit.size() ? ", and " : ", " ) );
          fits += "\"" + fit[i].toString() + "\"";
        }
        fits += ( fit.size() == 2 ? " fit" : " all fit" );
        if ( !override.empty() )
          NCRYSTAL_THROW2( BadInput, "The value \"" << override << "\" of the"
                           " \"spacegroup\" option is ambiguous (" << fits
                           << "). Please select one of these explicitly with"
                           " the \"spacegroup\" option." );
        NCRYSTAL_THROW2( BadInput, "The CIF data is ambiguous about the space"
                         " group setting (" << fits << "). Please select one"
                         " of these explicitly with the \"spacegroup\""
                         " option." );
      }

      //Settings from the space group symbol (Hall, else Hermann-Mauguin, else
      //number), and a description of the symbol used (or of the last one not
      //recognised, empty if there is none):
      struct SymbolSettings {
        std::vector<SpaceGroup> settings;
        std::string descr;
        bool fromHM = false;
      };
      SymbolSettings symbolSettings( const StructureItems& s )
      {
        SymbolSettings res;
        const auto hall = firstValue( s.hallSymbol );
        if ( hall.has_value() ) {
          res.descr = "Hall symbol \"" + hall.to_string() + "\"";
          res.settings = settingsFromHallSymbol( hall );
          if ( !res.settings.empty() )
            return res;
        }
        const auto hm = firstValue( s.hmSymbol );
        if ( hm.has_value() ) {
          res.descr = "space group symbol \"" + hm.to_string() + "\"";
          res.settings = settingsFromHMSymbol( hm );
          //(the PDB writes rhombohedral groups on hexagonal axes as "H 3",
          //"H 3 2", etc.):
          const auto hmt = hm.trimmed();
          if ( res.settings.empty() && s.macromolecular.has_value()
               && hmt.size() > 2 && hmt.startswith( StrView::make("H ") ) ) {
            const std::string r = "R" + hmt.substr( 1 ).to_string() + ":h";
            res.settings = settingsFromHMSymbol( r );
          }
          res.fromHM = !res.settings.empty();
          if ( res.fromHM )
            return res;
        }
        const auto n = firstValue( s.itNumber );
        if ( n.has_value() ) {
          res.descr = "space group number \"" + n.to_string() + "\"";
          const auto nn = n.trimmed();
          Optional<std::int64_t> i;
          if ( !nn.empty() && nn.contains_only( "0123456789" ) )
            i = nn.toInt();
          if ( i.has_value() && i.value() >= 1 && i.value() <= 230 ) {
            res.descr = "space group number " + std::to_string( i.value() );
            res.settings = SpaceGroup::settingsOfNumber(
              static_cast<unsigned>( i.value() ) );
          }
        }
        return res;
      }

      //Settings and symbols for messages, e.g. '"P 1 2 1" (setting 3:b)', or
      //'one of "R -3 m:H" (setting 166:h), "R -3 m:R" (setting 166:r)':
      std::string describeSettings( const std::vector<SpaceGroup>& v )
      {
        std::string res = ( v.size() > 1 ? "one of " : "" );
        for ( auto i : ncrange( v.size() ) )
          res += ( i ? ", \"" : "\"" ) + std::string( v[i].hmSymbol() )
            + "\" (setting " + v[i].toString() + ")";
        return res;
      }

      //The settings of an explicitly given space group: a setting (e.g.
      //"70:1"), a Hermann-Mauguin or a Hall symbol, or a symbol prefixed with
      //"HM:" or "Hall:" (case-insensitive, empty if not such a symbol).
      //Unprefixed strings whose Hermann-Mauguin and Hall readings differ (e.g.
      //"P 2"), or which are neither a symbol nor a setting, are BadInput:
      std::vector<SpaceGroup> overrideSettings( StrView given )
      {
        const auto t = given.trimmed();
        constexpr auto pHM = StrView::make("HM:");
        constexpr auto pHall = StrView::make("Hall:");
        if ( t.startswithUncased( pHM ) )
          return settingsFromHMSymbol( t.substr( pHM.size() ).trimmed() );
        if ( t.startswithUncased( pHall ) )
          return settingsFromHallSymbol( t.substr( pHall.size() ).trimmed() );
        const auto hm = settingsFromHMSymbol( t );
        const auto hall = settingsFromHallSymbol( t );
        if ( !hm.empty() && !hall.empty() && hm != hall ) {
          //Two different settings as examples:
          auto ex = hm;
          for ( auto& s : hall )
            if ( std::find( ex.begin(), ex.end(), s ) == ex.end() )
              ex.push_back( s );
          nc_assert_always( ex.size() >= 2 );
          NCRYSTAL_THROW2( BadInput, "Space group \"" << t << "\" is"
                           " ambiguous: as Hermann-Mauguin symbol it is "
                           << describeSettings( hm ) << ", as Hall symbol "
                           << describeSettings( hall ) << ". Please give the"
                           " setting instead (e.g. \"" << ex[0].toString()
                           << "\" or \"" << ex[1].toString() << "\"), or"
                           " prefix the symbol with \"HM:\" or \"Hall:\"" );
        }
        if ( !hm.empty() )
          return hm;
        if ( !hall.empty() )
          return hall;
        auto p = SpaceGroup::tryParse( t, SpaceGroupParseMode::Strict );
        if ( p.setting.has_value() )
          return { p.setting.value() };
        const auto ishift = t.find( " (" );
        if ( ishift != t.npos && t.endswith( ')' ) )
          NCRYSTAL_THROW2( BadInput, "Unknown spacegroup \""
                           << t.substr( 0, ishift ) << " @ "
                           << t.substr( ishift + 2, t.size() - ishift - 3 )
                           << "\": only the origin shifts of the tabulated"
                           " Hall symbols are supported (cf."
                           " ncrystal_cif2ncmat --list-spacegroups)" );
        std::string why = p.errorMsg;
        if ( !why.empty() && why.front() >= 'A' && why.front() <= 'Z' )
          why.front() = static_cast<char>( why.front() - 'A' + 'a' );
        NCRYSTAL_THROW2( BadInput, "Unknown spacegroup \"" << t << "\": not a"
                         " known Hermann-Mauguin or Hall symbol, and " << why );
      }

      //Splits a (lower-cased) setting code into a leading or trailing origin
      //or cell choice digit (1-3, else 0), and the rest:
      std::pair<char,std::string> splitCode( std::string c )
      {
        auto isDigit = []( char ch ) { return ch >= '1' && ch <= '3'; };
        if ( c.size() > 1 && isDigit( c.front() ) )
          return { c.front(), c.substr( 1 ) };
        if ( !c.empty() && isDigit( c.back() ) )
          return { c.back(), c.substr( 0, c.size() - 1 ) };
        return { 0, c };
      }

      //Whether a _space_group_IT_coordinate_system_code (trimmed, non-empty)
      //fits a setting: the digit and the rest (if given) must equal those of
      //the choice code, ignoring case (so "abc" fits both 70:1 and 70:2,
      //which are 70:1abc and 70:2abc, and "2" fits 14:b2). Also fitting are
      //any digit for a monoclinic choice without one (e.g. "b1" for 3:b), and
      //the redundant "1" for tetragonal and cubic groups with one setting,
      //and "h" for trigonal and hexagonal groups without a choice code:
      bool codeFits( StrView code, const SpaceGroup& sg )
      {
        const auto c = splitCode( lowerCase( code.to_string() ) );
        auto s = splitCode( lowerCase( sg.choice() ) );
        const auto cs = sg.crystalSystem();
        if ( cs == SGCrystalSystem::Orthorhombic && s.second.empty() )
          s.second = "abc";//(e.g. 70:2 is 70:2abc)
        if ( c.first && c.first != s.first ) {
          const bool anyDigit = ( cs == SGCrystalSystem::Monoclinic
                                  && !s.first );
          const bool redundant1 = ( c.first == '1' && c.second.empty()
                                    && !sg.hasMultipleSettings()
                                    && ( cs == SGCrystalSystem::Tetragonal
                                         || cs == SGCrystalSystem::Cubic ) );
          if ( !anyDigit && !redundant1 )
            return false;
        }
        if ( !c.second.empty() && c.second != s.second ) {
          const bool trigHex = ( cs == SGCrystalSystem::Trigonal
                                 || cs == SGCrystalSystem::Hexagonal );
          const bool redundantH = ( trigHex && c.second == "h" && !c.first
                                    && s.second.empty() && !s.first );
          if ( !redundantH )
            return false;
        }
        return true;
      }

      //E.g. "both 227:1 and 227:2", or "68:1, 68:2, and 68:1ba-c":
      std::string listBoth( const std::vector<SpaceGroup>& v )
      {
        std::string res = ( v.size() == 2 ? "both " : "" );
        for ( auto i : ncrange( v.size() ) ) {
          if ( i )
            res += ( v.size() == 2 ? " and "
                     : ( i + 1 == v.size() ? ", and " : ", " ) );
          res += v[i].toString();
        }
        return res;
      }

      bool containsUncased( StrView hay, StrView needle )
      {
        if ( needle.size() > hay.size() )
          return false;
        for ( auto i : ncrange( hay.size() - needle.size() + 1 ) )
          if ( hay.substr( i ).startswithUncased( needle ) )
            return true;
        return false;
      }

      //Whether the operations (translations modulo 1) form a group, i.e.
      //contain the identity and are closed under products:
      bool formsGroup( std::vector<SymOp> ops )
      {
        std::sort( ops.begin(), ops.end() );
        ops.erase( std::unique( ops.begin(), ops.end() ), ops.end() );
        if ( !std::any_of( ops.begin(), ops.end(),
                           []( const SymOp& o ) { return o.isIdentity(); } ) )
          return false;
        for ( auto& a : ops )
          for ( auto& b : ops )
            if ( !std::binary_search( ops.begin(), ops.end(), a * b ) )
              return false;
        return true;
      }

      [[noreturn]] void throwSymopError( const std::string& why,
                                         const Document& doc,
                                         bool permissiveHint )
      {
        std::string msg = ( "The symmetry operations listed in the CIF data "
                            + why + ". Please use a CIF file that either lists"
                            " all atoms of the unit cell with space group P 1,"
                            " or lists the symmetry operations of a standard"
                            " space group setting consistent with its space"
                            " group symbol." );
        if ( permissiveHint )
          msg += ( " Alternatively, try permissive mode (at your own risk)." );
        const auto& raw = doc.textData().rawData();
        if ( containsUncased( StrView( raw.begin(), raw.end() - raw.begin() ),
                              "pymatgen" ) )
          msg += ( " This file was written by pymatgen, as are Materials"
                   " Project downloads. For Materials Project entries, the"
                   " \"Conventional Standard\" CIF download from the website"
                   " works, or pass the ID as \"mpid::<number>\" instead of a"
                   " file name to have NCrystal download that itself." );
        NCRYSTAL_THROW( BadInput, msg );
      }
    }
  }
}

NCC::CIFSetting NCC::chooseSetting( const Document& doc,
                                   const StructureItems& s,
                                   CIFPermissive permissive,
                                   StrView overrideSpacegroup,
                                   const CIFWarnFct& warnfct )
{
#ifndef NDEBUG
  nc_assert_always( bool(warnfct) );
  nc_assert_always( s.block( doc ).index() < doc.nBlocks() );
#endif
  if ( overrideSpacegroup.has_value() ) {
    const auto o = overrideSpacegroup.to_string();
    warnfct( "Overriding spacegroup to \"" + o + "\" due to explicit request" );
    const auto settings = overrideSettings( overrideSpacegroup );
    if ( settings.empty() )
      NCRYSTAL_THROW2( BadInput, "Unknown spacegroup: \"" << o << "\"" );
    return { resolve( settings, doc, s, "space group \"" + o + "\"", o ), {} };
  }

  //The listed operations (the first tag with values):
  std::vector<StrView> ops;
  for ( auto& o : s.operations ) {
    for ( auto i : ncrange( o.values.size() ) )
      if ( !isNull( o.values[i] ) )
        ops.push_back( o.values[i].text );
    if ( !ops.empty() )
      break;
  }
  const auto sym = symbolSettings( s );
  const bool isPermissive = ( permissive == CIFPermissive::YES );

  //The setting code (if any), cross-checked against the settings found
  //without it (any of which must fit):
  StrView code;
  std::string codeTag, codeDescr;
  if ( s.itCoordSystemCode.has_value() ) {
    code = s.itCoordSystemCode.value().value.text.trimmed();
    codeTag = s.itCoordSystemCode.value().tag.to_string();
    codeDescr = codeTag + " \"" + code.to_string() + "\"";
  }
  auto checkCode = [&]( const std::vector<SpaceGroup>& v,
                        const std::string& from )
  {
    if ( code.empty() )
      return;
    for ( auto& e : v )
      if ( codeFits( code, e ) )
        return;
    const std::string msg = ( "The " + codeDescr + " in the CIF data does not"
                              " fit the setting " + listSettings( v )
                              + " given by the " + from );
    if ( !isPermissive )
      NCRYSTAL_THROW2( BadInput, msg << ". Please correct the CIF data, or"
                       " select the setting explicitly with the"
                       " \"spacegroup\" option. Alternatively, try"
                       " permissive mode (at your own risk)." );
    warnfct( msg + ", so it is ignored (accepted due to permissive mode)" );
  };

  //The setting from the symbol. Where several settings of a Hermann-Mauguin
  //symbol fit the cell, the setting code decides (with a warning):
  auto fromSymbol = [&]( bool hasOps )
  {
    if ( !code.empty() && sym.fromHM && sym.settings.size() > 1 ) {
      std::vector<SpaceGroup> fit, match;
      for ( auto& e : sym.settings )
        if ( cellFits( e, doc, s ) )
          fit.push_back( e );
      for ( auto& e : fit )
        if ( codeFits( code, e ) )
          match.push_back( e );
      if ( fit.size() > 1 ) {
        const std::string pfx = ( "The " + sym.descr + " fits "
                                  + listBoth( fit ) + ", and the CIF data has"
                                  + ( hasOps ? " no usable" : " no" )
                                  + " symmetry operations or Hall symbol to"
                                  " decide between them." );
        if ( match.size() != 1 )
          NCRYSTAL_THROW2( BadInput, pfx << " The " << codeDescr << " does"
                           " not single out one of them. Please select the"
                           " setting explicitly with the \"spacegroup\""
                           " option." );
        warnfct( pfx + " Setting " + match.front().toString() + " is used,"
                 " based only on " + codeTag + ". Please verify this, or"
                 " select the setting explicitly with the \"spacegroup\""
                 " option." );
        return match.front();
      }
    }
    auto setting = resolve( sym.settings, doc, s, sym.descr );
    checkCode( { setting }, sym.descr );
    return setting;
  };

  if ( ops.empty() )
    return { fromSymbol( false ), {} };

  std::vector<SpaceGroup> fromOps;
  std::string why;
  std::vector<SymOp> symops;
  symops.reserve( ops.size() );
  for ( auto& o : ops ) {
    auto p = SymOp::tryParse( o );
    if ( !p.op.has_value() ) {
      why = "could not be parsed (" + p.errorMsg + ")";
      break;
    }
    symops.push_back( p.op.value() );
  }
  bool isGroup = false;
  if ( why.empty() ) {
    fromOps = settingsFromOperations( symops );
    if ( fromOps.empty() ) {
      isGroup = formsGroup( symops );
      why = ( isGroup ? "form a group which is not that of a tabulated space"
              " group setting" : "are not those of a tabulated space group"
              " setting (and do not form a group)" );
    }
  }
  if ( !fromOps.empty() ) {
    //(a few settings share their operations, then any is fine):
    const auto& setting = fromOps.front();
    if ( !sym.settings.empty() ) {
      bool same = false;
      for ( auto& e : sym.settings )
        same = same || ( e.number() == setting.number() );
      if ( !same ) {
        why = ( "are those of space group "
                + std::to_string( setting.number() ) + ", but the "
                + sym.descr + " is that of space group "
                + std::to_string( sym.settings.front().number() ) );
        if ( !isPermissive )
          throwSymopError( why, doc, true );
        warnfct( "The symmetry operations listed in the CIF data " + why
                 + ". The listed operations are used (accepted due to"
                 " permissive mode)" );
      }
    }
    checkCode( fromOps, "symmetry operations listed" );
    return { setting, {} };
  }
  if ( !isPermissive )
    throwSymopError( why, doc, isGroup || !sym.settings.empty() );
  if ( isGroup ) {
    warnfct( "The symmetry operations listed in the CIF data " + why
             + ", so the sites are expanded with them into space group P 1"
             " (accepted due to permissive mode)" );
    return { SpaceGroup( "1", SpaceGroupParseMode::Strict ),
             std::move( symops ) };
  }
  auto setting = fromSymbol( true );
  warnfct( "The symmetry operations listed in the CIF data " + why + ", so the "
           + sym.descr + " is used (accepted due to permissive mode)" );
  return { setting, {} };
}

NC::SGCellConstraints::SnapResult
NCC::snapCell( const Document& doc, const StructureItems& s,
               const SpaceGroup& sg )
{
  double v[6], e[6];
  for ( auto i : ncrange( 6 ) ) {
    const auto x = parseCIFNumber( s.cell[i].text );
    if ( !x.has_value() )
      NCRYSTAL_THROW2( BadInput, "Invalid cell parameter in CIF data in "
                       << describeLocation( s.block( doc ), s.cell[i].line )
                       << ": \"" << s.cell[i].text << "\"" );
    v[i] = x.value().value;
    e[i] = x.value().roundingError;
  }
  using Tol = SGCellConstraints::Tolerances;
  return SGSymmetry::get( sg ).cellConstraints()
    .trySnap( { v[0], v[1], v[2], v[3], v[4], v[5] }, Tol::lenient(),
              { e[0], e[1], e[2], e[3], e[4], e[5] } );
}
