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

#include "NCNXS2NCMAT.hh"
#include "NCrystal/internal/sgsym/NCSGSymmetry.hh"
#include "NCrystal/internal/sgsym/NCSGIdentify.hh"
#include "NCrystal/internal/utils/NCString.hh"
#include "NCrystal/internal/utils/NCAtomUtils.hh"
#include <numeric>

namespace NC = NCrystal;

namespace NCRYSTAL_NAMESPACE {
  namespace {

    double parseNumber( const std::string& ctx, const std::string& s,
                        const std::string& what )
    {
      double v;
      if ( !safe_str2dbl( s, v ) || !std::isfinite( v ) )
        NCRYSTAL_THROW2( BadInput, ctx << "Invalid number \"" << s << "\" for "
                         << what );
      return v;
    }

    //A bare number selects the first setting compatible with the cell (the
    //default one, unless e.g. the cell of an R space group has rhombohedral
    //axes):
    SpaceGroup parseSpaceGroup( const std::string& ctx, const std::string& s,
                                const CellParameters& cell )
    {
      if ( !s.empty() && contains_only( s, "0123456789" ) ) {
        std::int32_t nb;
        if ( !safe_str2int( s, nb ) || nb < 1 || nb > 230 )
          NCRYSTAL_THROW2( BadInput, ctx << "Invalid space_group \"" << s
                           << "\" (numbers must be from 1 to 230)" );
        auto v = settingsCompatibleWithCell( static_cast<unsigned>( nb ), cell );
        if ( v.empty() )
          NCRYSTAL_THROW2( BadInput, ctx << "Lattice parameters incompatible"
                           " with space group " << nb );
        return v.front();
      }
      if ( !s.empty() && s[0] >= '0' && s[0] <= '9' ) {
        auto r = SpaceGroup::tryParse( s, SpaceGroupParseMode::Relaxed );
        if ( !r.setting.has_value() )
          NCRYSTAL_THROW2( BadInput, ctx << "Invalid space_group \"" << s
                           << "\": " << r.errorMsg );
        return r.setting.value();
      }
      auto v = settingsFromHallSymbol( s );
      if ( v.empty() )
        NCRYSTAL_THROW2( BadInput, ctx << "Invalid space_group \"" << s
                         << "\" (must be a number from 1 to 230, optionally with a"
                         " setting like 227:2, or the Hall symbol of a"
                         " standard setting)" );
      //Only settings with identical operations share a Hall symbol, so the
      //first is as good as any:
      return v.front();
    }

    std::string fmtCoordinate( double x )
    {
      x -= std::floor( x );
      if ( !( x < 1.0 ) )
        x = 0.0;
      return SgFmt::fractionalCoordinate( x, 1e-12 );
    }

    struct Atom {
      unsigned lineno;
      std::string label;
      double mass, bcoh, sigma_inc, sigma_abs;
      Optional<double> debye_temp;
      Vector pos;
    };

    struct Element {
      std::string label;
      double mass, bcoh, sigma_inc, sigma_abs, debye_temp;
      std::vector<Vector> sites;
      std::size_t natoms = 0;
    };

  }
}

std::string NC::nxs2ncmat( const std::string& nxs_text,
                           const std::string& srcname,
                           const NXS2NCMATOptions& opts )
{
  const std::string ctx = "Invalid .nxs data in \"" + srcname + "\": ";
  Optional<std::string> spacegroup;
  std::map<std::string,double> numbers;
  std::vector<Atom> atoms;

  VectS lines = split2( nxs_text, 0, '\n' );
  for ( auto& l : lines )
    if ( endswith( l, '\r' ) )
      l.pop_back();
  while ( !lines.empty() && trim2( lines.back() ).empty() )
    lines.pop_back();

  unsigned lineno = 0;
  for ( const auto& line : lines ) {
    ++lineno;
    const std::string t = trim2( line );
    if ( t.empty() || t[0] == '#' )
      continue;
    const auto ieq = t.find( '=' );
    if ( ieq == std::string::npos )
      continue;
    const std::string key = trim2( t.substr( 0, ieq ) );
    const std::string rest = t.substr( ieq + 1 );
    const std::string value = trim2( rest.substr( 0, rest.find_first_of( "#!;=" ) ) );
    auto where = [lineno,&key](){ return key + " in line " + std::to_string( lineno ); };
    if ( key == "add_atom" ) {
      VectS f = split2( value );
      if ( f.size() != 8 && f.size() != 9 )
        NCRYSTAL_THROW2( BadInput, ctx << "Invalid " << where() << ": \""
                         << value << "\" (expected 8 or 9 fields: label b_coh sigma_inc"
                         " sigma_abs molar_mass [debye_temp] x y z)" );
      AtomUtils::AtomSymbol sym( f.at(0) );
      if ( !sym.isElement() && !sym.isIsotope() )
        NCRYSTAL_THROW2( BadInput, ctx << "Invalid " << where() << ": \""
                         << f.at(0) << "\" is not an element symbol" );
      Atom a;
      a.lineno = lineno;
      a.label = sym.prettyName();
      a.bcoh = parseNumber( ctx, f.at(1), "b_coh of " + where() );
      a.sigma_inc = parseNumber( ctx, f.at(2), "sigma_inc of " + where() );
      a.sigma_abs = parseNumber( ctx, f.at(3), "sigma_abs of " + where() );
      a.mass = parseNumber( ctx, f.at(4), "molar_mass of " + where() );
      if ( f.size() == 9 )
        a.debye_temp = parseNumber( ctx, f.at(5), "debye_temp of " + where() );
      const std::size_t ip = f.size() - 3;
      a.pos = Vector( parseNumber( ctx, f.at(ip), "x of " + where() ),
                      parseNumber( ctx, f.at(ip+1), "y of " + where() ),
                      parseNumber( ctx, f.at(ip+2), "z of " + where() ) );
      if ( !( a.mass > 0.0 ) || a.sigma_inc < 0.0 || a.sigma_abs < 0.0
           || ( a.debye_temp.has_value() && !( a.debye_temp.value() > 0.0 ) ) )
        NCRYSTAL_THROW2( BadInput, ctx << "Invalid " << where() << ": \""
                         << value << "\" (molar_mass and debye_temp must be positive,"
                         " cross sections non-negative)" );
      atoms.push_back( std::move( a ) );
      continue;
    }
    const bool isnum = ( key == "lattice_a" || key == "lattice_b"
                         || key == "lattice_c" || key == "lattice_alpha"
                         || key == "lattice_beta" || key == "lattice_gamma"
                         || key == "debye_temp" );
    if ( !isnum && key != "space_group" )
      continue;//unknown or unused key
    if ( ( key == "space_group" && spacegroup.has_value() ) || numbers.count( key ) )
      NCRYSTAL_THROW2( BadInput, ctx << "Repeated key " << where() );
    if ( key == "space_group" )
      spacegroup = value;
    else
      numbers[key] = parseNumber( ctx, value, where() );
  }

  if ( !spacegroup.has_value() )
    NCRYSTAL_THROW2( BadInput, ctx << "Missing space_group" );
  if ( atoms.empty() )
    NCRYSTAL_THROW2( BadInput, ctx << "Missing add_atom (at least one atom"
                     " site is required)" );
  if ( !numbers.count( "lattice_a" ) )
    NCRYSTAL_THROW2( BadInput, ctx << "Missing lattice_a" );

  auto num = [&numbers]( const char * key, double defval )
  {
    auto it = numbers.find( key );
    return it == numbers.end() ? defval : it->second;
  };
  CellParameters cell{ num( "lattice_a", 0.0 ), num( "lattice_b", 0.0 ),
                       num( "lattice_c", 0.0 ), num( "lattice_alpha", 0.0 ),
                       num( "lattice_beta", 0.0 ), num( "lattice_gamma", 0.0 ) };

  const SpaceGroup sg = parseSpaceGroup( ctx, spacegroup.value(), cell );
  const SGSymmetry& sym = SGSymmetry::get( sg );
  {
    auto r = sym.cellConstraints().tryComplete( cell );
    if ( !r.cell.has_value() )
      NCRYSTAL_THROW2( BadInput, ctx << "Lattice parameters incompatible with"
                       " space group " << sg << ": " << r.errorMsg.value() );
    cell = r.cell.value();
  }

  const double global_debye_temp = num( "debye_temp", 300.0 );
  if ( !( global_debye_temp > 0.0 ) )
    NCRYSTAL_THROW2( BadInput, ctx << "Invalid debye_temp (must be positive)" );

  std::vector<Element> elements;
  for ( const auto& a : atoms ) {
    const double dt = a.debye_temp.value_or( global_debye_temp );
    auto it = std::find_if( elements.begin(), elements.end(),
                            [&a]( const Element& e ) { return e.label == a.label; } );
    if ( it == elements.end() ) {
      elements.push_back( { a.label, a.mass, a.bcoh, a.sigma_inc, a.sigma_abs,
                            dt, {}, 0 } );
      it = std::prev( elements.end() );
    } else if ( it->mass != a.mass || it->bcoh != a.bcoh
                || it->sigma_inc != a.sigma_inc || it->sigma_abs != a.sigma_abs
                || it->debye_temp != dt ) {
      NCRYSTAL_THROW2( BadInput, ctx << "Atom data or Debye temperature of "
                       << a.label << " in add_atom in line " << a.lineno << " differs from"
                       " that of an earlier site of the same element" );
    }
    it->sites.push_back( a.pos );
    it->natoms += expandSiteToOrbit( sym, cell, a.pos, 1.0,
                                     SGSiteTolerances::strict() ).positions.size();
  }
  std::size_t natoms_total = 0;
  for ( const auto& e : elements )
    natoms_total += e.natoms;

  std::ostringstream out;
  out << "NCMAT v8\n# Generated by NCrystal from .nxs data.\n";
  if ( opts.include_nxs_as_comment ) {
    out << "#\n# Input .nxs data:\n#\n";
    for ( const auto& l : lines ) {
      std::string tl = l;
      while ( !tl.empty() && isWhiteSpace( tl.back() ) )
        tl.pop_back();
      out << ( tl.empty() ? "#" : "#   " ) << tl << '\n';
    }
  }
  out << "@CELL\n  lengths " << fmt( cell.a ) << ' ' << fmt( cell.b )
      << ' ' << fmt( cell.c ) << "\n  angles " << fmt( cell.alpha )
      << ' ' << fmt( cell.beta ) << ' ' << fmt( cell.gamma ) << '\n'
      << "@SPACEGROUP\n  " << sg.toString() << '\n'
      << "@ATOMSITES\n";
  for ( const auto& e : elements )
    for ( const auto& p : e.sites )
      out << "  " << e.label << ' ' << fmtCoordinate( p.x() ) << ' '
          << fmtCoordinate( p.y() ) << ' ' << fmtCoordinate( p.z() ) << '\n';
  if ( !opts.ignore_atomdata ) {
    out << "@ATOMDB\n";
    for ( const auto& e : elements )
      out << "  " << e.label << ' ' << fmt( e.mass ) << "u "
          << fmt( e.bcoh ) << "fm " << fmt( e.sigma_inc ) << "b "
          << fmt( e.sigma_abs ) << "b\n";
  }
  for ( const auto& e : elements ) {
    const std::size_t g = std::gcd( e.natoms, natoms_total );
    out << "@DYNINFO\n  element " << e.label << "\n  fraction "
        << e.natoms / g;
    if ( natoms_total != g )
      out << '/' << natoms_total / g;
    out << "\n  type vdosdebye\n  debye_temp " << fmt( e.debye_temp )
        << '\n';
  }
  return out.str();
}
