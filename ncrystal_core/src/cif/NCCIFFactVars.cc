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

#include "NCrystal/internal/cif/NCCIFFactVars.hh"
#include "NCrystal/internal/cif/NCNCMATUtils.hh"
#include "NCrystal/internal/sgsym/NCSGIdentify.hh"
#include "NCrystal/internal/utils/NCAtomUtils.hh"

namespace NC = NCrystal;
namespace NCC = NCrystal::CIF;

namespace NCRYSTAL_NAMESPACE {
  namespace CIF {
    namespace {

      //"SG" or "SG @ SHIFT" (for "SG (SHIFT)", since parentheses are not
      //allowed in cfg values):
      std::string normSpacegroup( const std::string& s )
      {
        const StrView t = StrView( s ).trimmed();
        const auto i = t.find( '@' );
        if ( i == t.npos ) {
          if ( t.empty() )
            NCRYSTAL_THROW( BadInput, "Empty space group setting" );
          return t.to_string();
        }
        const auto sg = t.substr( 0, i ).trimmed();
        const auto shift = t.substr( i + 1 ).trimmed();
        if ( sg.empty() || shift.empty() || shift.contains( '@' ) )
          NCRYSTAL_THROW2( BadInput, "Invalid space group setting \"" << t
                           << "\" (an origin shift must be given after \"@\","
                           " e.g. \"P 62 2 @ 0 0 4\" for \"P 62 2 (0 0 4)\")" );
        return sg.to_string() + " @ " + shift.to_string();
      }

      std::string normBlock( const std::string& s )
      {
        const StrView t = StrView( s ).trimmed();
        if ( t.empty() || t.contains( ' ' )
             || !isSimpleASCII( t.data_begin(), t.size(), AllowTabs::No,
                                AllowNewLine::No ) )
          NCRYSTAL_THROW2( BadInput, "Invalid CIF data block name: \""
                           << t << '"' );
        return lowerCase( t.to_string() );//(compared case-insensitively)
      }

      std::string normRefiner( const std::string& s )
      {
        const StrView t = StrView( s ).trimmed();
        if ( t == "0" )
          return "none";
        if ( t.empty() )
          NCRYSTAL_THROW( BadInput, "Empty structure refiner name (use"
                          " \"none\" for no refinement)" );
        if ( !t.contains_only( "abcdefghijklmnopqrstuvwxyz"
                               "ABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789_-" ) )
          NCRYSTAL_THROW2( BadInput, "Invalid structure refiner name: \""
                           << t << '"' );
        return t.to_string();
      }

      //Non-empty trimmed items separated by '@', joined again:
      VectS splitItems( const std::string& s, const char * what )
      {
        VectS res;
        for ( auto& e : StrView( s ).split( '@' ) ) {
          auto t = e.trimmed();
          if ( t.empty() )
            NCRYSTAL_THROW2( BadInput, "Empty " << what << " in \"" << s
                             << "\" (several must be separated by \"@\")" );
          res.push_back( t.to_string() );
        }
        return res;
      }

      std::string normRemap( const std::string& s )
      {
        auto items = splitItems( s, "remap" );
        for ( auto& e : items )
          if ( !NCMATUtils::parseAtomComposition( e ).name.has_value() )
            NCRYSTAL_THROW2( BadInput, "Invalid remap \"" << e << "\" (should"
                             " be like \"Cs is 0.75 Rb 0.25 K\")" );
        return joinstr( items, StrView::make("@") );
      }

      //Validated atom data lines with single spaces, sorted by label (the
      //first word), the last line of a label replacing earlier ones (as
      //NCMATComposer does):
      std::string normAtomData( const std::string& s )
      {
        std::map<std::string,std::string> m;
        for ( auto& e : splitItems( s, "atom data line" ) ) {
          VectS w;
          for ( auto& x : StrView( e ).split() )
            w.push_back( x.to_string() );
          bool ok = ( w.size() == 5 );
          if ( ok ) {
            try {
              validateAtomDBLine( w, supported_ncmat_format_version_max );
            } catch ( Error::BadInput& ) {
              ok = false;
            }
          }
          if ( !ok )
            NCRYSTAL_THROW2( BadInput, "Invalid atom data line \"" << e
                             << "\" (should be like \"Si 28.09u 4.1491fm"
                             " 0.004b 0.171b\")" );
          m[w.front()] = joinstr( w, StrView::make(" ") );
        }
        VectS res;
        for ( auto& e : m )
          res.push_back( std::move( e.second ) );
        return joinstr( res, StrView::make("@") );
      }

      //The space group with any origin shift after " @ " in the parentheses
      //of Hall symbols (a zero shift is dropped):
      std::string decodeSpacegroup( const std::string& s )
      {
        const auto i = s.find( " @ " );
        if ( i == s.npos )
          return s;
        const auto shift = StrView( s ).substr( i + 3 ).split();
        if ( std::all_of( shift.begin(), shift.end(),
                          []( StrView e ) { return e == "0"; } ) )
          return s.substr( 0, i );
        return s.substr( 0, i ) + " (" + s.substr( i + 3 ) + ')';
      }

      std::vector<std::pair<std::string,AtomComposition>>
      decodeRemap( const std::string& s )
      {
        std::vector<std::pair<std::string,AtomComposition>> res;
        for ( auto& e : StrView( s ).split( '@' ) ) {
          auto pc = NCMATUtils::parseAtomComposition( e );
          nc_assert_always( pc.name.has_value() );
          res.emplace_back( std::move( pc.name.value() ),
                            std::move( pc.composition ) );
        }
        return res;
      }

      VectS decodeAtomData( const std::string& s )
      {
        VectS res;
        for ( auto& e : StrView( s ).split( '@' ) )
          res.push_back( e.to_string() );
        return res;
      }

      //BadInput with a hint for raw space group values with characters not
      //allowed in cfg values: the setting (e.g. "161:2") for Hall symbols
      //with '*' or '"', and the "@" form for origin shifts in parentheses:
      void checkSpacegroupChars( StrView raw )
      {
        if ( !raw.has_value() )
          return;
        const auto t = raw.trimmed();
        if ( t.contains_any( "*\"" ) ) {
          constexpr auto pHall = StrView::make("Hall:");
          const auto sym = ( t.startswithUncased( pHall )
                             ? t.substr( pHall.size() ).trimmed() : t );
          const auto v = settingsFromHallSymbol( sym );
          if ( v.size() == 1 )
            NCRYSTAL_THROW2( BadInput, "Space group \"" << t << "\" contains"
                             " characters not allowed in cfg values. Please"
                             " give the setting \"" << v.front().toString()
                             << "\" instead" );
          NCRYSTAL_THROW2( BadInput, "Space group \"" << t << "\" contains"
                           " characters not allowed in cfg values" );
        }
        const auto i0 = t.find( '(' );
        if ( i0 == t.npos && !t.contains( ')' ) )
          return;
        const auto rest = ( i0 == t.npos ? StrView() : t.substr( i0 + 1 ) );
        if ( rest.has_value() && !rest.contains( '(' )
             && rest.find( ')' ) + 1 == rest.size() ) {
          const auto sg = t.substr( 0, i0 ).trimmed();
          const auto shift = rest.substr( 0, rest.size() - 1 ).trimmed();
          if ( !sg.empty() && !shift.empty() )
            NCRYSTAL_THROW2( BadInput, "Space group \"" << t << "\": please"
                             " give the origin shift after \"@\" instead of"
                             " in parentheses (\"" << sg << " @ " << shift
                             << "\")" );
        }
        NCRYSTAL_THROW2( BadInput, "Space group \"" << t << "\": parentheses"
                         " are not allowed, please give any origin shift"
                         " after \"@\" (e.g. \"P 62 2 @ 0 0 4\" for"
                         " \"P 62 2 (0 0 4)\")" );
      }
    }
  }
}

//NB: Keep the tolerance defaults in sync with the help texts in
//ncrystal_python/src/NCrystal/_cli_cif2ncmat.py:
NCC::CIFFactVars::CIFFactVars()
  : permissive{ "cif", "permissive", "Permissive mode, in which some problems"
                " with the CIF data give warnings instead of errors.", false },
    block{ "cif", "block", "Name of the data block with the crystal structure"
           " (without \"data_\"), needed if there are several.", NullOpt,
           normBlock },
    spacegroup{ "cif", "spacegroup", "Space group setting to use instead of"
                " the one of the CIF data, with the origin shift of a"
                " tabulated Hall symbol after \"@\" (e.g. \"P 62 2 @ 0 0 4\""
                " for \"P 62 2 (0 0 4)\").",
                NullOpt, normSpacegroup },
    refiner{ "cif", "refiner", "Structure refiner, e.g. \"spglib\" (\"none\""
             " or \"0\" for no refinement).", std::string( "none" ),
             normRefiner },
    tol_symprec{ "cif", "tol_symprec", "Tolerance of positions for symmetry"
                 " checks.", 0.01, 0.0, 0.5, FactCfg::Bounds::OpenMin },
    tol_uij{ "cif", "tol_uij", "Relative tolerance of displacements (Uiso"
             " included).", 1e-3, 0.0, CIFLoadCfg::tol_rel_max,
             FactCfg::Bounds::OpenMin },
    tol_occu{ "cif", "tol_occu", "Relative tolerance of site occupancies.",
              1e-3, 0.0, CIFLoadCfg::tol_rel_max, FactCfg::Bounds::OpenMin },
    nomerge{ "cif", "nomerge", "Do not give equivalent sites a common NCMAT"
             " label.", false },
    remap{ "cif", "remap", "Replace elements or isotopes by compositions,"
           " e.g. \"Cs is 0.75 Rb 0.25 K\" (several separated by \"@\").",
           NullOpt, normRemap },
    uisotemp{ "cif", "uisotemp", "Temperature at which the Uiso values were"
              " measured (if not set: from the CIF data).", NullOpt },
    fallbackdt{ "cif", "fallbackdt", "Debye temperature for atoms without"
                " displacements.", Temperature{ 300.0 } },
    atomdata{ "cif", "atomdata", "Atom data lines for NCMAT, e.g. \"Si 28.09u"
              " 4.1491fm 0.004b 0.171b\" (several separated by \"@\").",
              NullOpt, normAtomData }
{
}

NC::FactCfg::VarDefList NCC::CIFFactVars::defs() const
{
  return { permissive.def(), block.def(), spacegroup.def(), refiner.def(),
           tol_symprec.def(), tol_uij.def(), tol_occu.def(), nomerge.def(),
           remap.def(), uisotemp.def(), fallbackdt.def(), atomdata.def() };
}

NCC::CIFLoadCfg NCC::CIFFactVars::loadCfg( const RawValues& r ) const
{
  checkSpacegroupChars( r.spacegroup );
  CIFLoadCfg c;
  c.permissive = ( permissive.directParse( r.permissive ).value()
                   ? CIFPermissive::YES : CIFPermissive::NO );
  auto bl = block.directParse( r.block );
  if ( bl.has_value() )
    c.block = bl.value();
  auto sg = spacegroup.directParse( r.spacegroup );
  if ( sg.has_value() )
    c.spacegroup = decodeSpacegroup( sg.value() );
  c.refiner = refiner.directParse( r.refiner ).value();
  c.tol_symprec = tol_symprec.directParse( r.tol_symprec ).value();
  c.tol_uij = tol_uij.directParse( r.tol_uij ).value();
  c.tol_occu = tol_occu.directParse( r.tol_occu ).value();
  c.nomerge = nomerge.directParse( r.nomerge ).value();
  auto rm = remap.directParse( r.remap );
  if ( rm.has_value() )
    c.remap = decodeRemap( rm.value() );
  c.uisotemp = uisotemp.directParse( r.uisotemp );
  c.fallbackdt = fallbackdt.directParse( r.fallbackdt ).value();
  auto ad = atomdata.directParse( r.atomdata );
  if ( ad.has_value() )
    c.atomdata = decodeAtomData( ad.value() );
  return c;
}
