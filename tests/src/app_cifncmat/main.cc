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

#include "NCrystal/internal/cif/NCCIFToNCMAT.hh"
#include <iostream>

//Tests of the NCMAT writer (CIF::headerComments and CIF::writeNCMAT) with
//crystals specified directly: header lines (formula, crystal system, source,
//notices and warnings), cells, labels, occupancies and dynamics.

namespace NC = NCrystal;
namespace NCC = NCrystal::CIF;

namespace {

  NC::AtomUtils::AtomComposition
  compos( std::vector<std::pair<const char*,double>> v )
  {
    NC::AtomUtils::AtomComposition c;
    for ( auto& e : v ) {
      c.names.push_back( e.first );
      c.fractions.push_back( e.second );
    }
    return NC::AtomUtils::normaliseAtomComposition( c );
  }

  //Adds a role with one site to spec (uiso 0 means no displacement):
  void addRole( NCC::CrystalSpec& spec,
                std::vector<std::pair<const char*,double>> composition,
                NC::Vector pos, unsigned multiplicity, double uiso = 0.01,
                double occupancy = 1.0 )
  {
    NCC::AtomRole r;
    r.composition = compos( composition );
    r.occupancy = occupancy;
    if ( uiso > 0.0 ) {
      NCC::AtomRole::Displacement d;
      d.uiso = uiso;
      d.temperature = NC::Temperature{ 300.0 };
      r.displacement = d;
    }
    NCC::AtomRole::Site s;
    s.position = pos;
    s.multiplicity = multiplicity;
    r.sites.push_back( std::move( s ) );
    spec.roles.push_back( std::move( r ) );
  }

  NCC::CrystalSpec makeSpec( const char * setting, NC::CellParameters cell )
  {
    NCC::CrystalSpec spec;
    spec.setting = NC::SpaceGroup( setting, NC::SpaceGroupParseMode::Relaxed );
    spec.cell = cell;
    return spec;
  }

  void showHeader( const char * title, const NCC::CrystalSpec& spec )
  {
    std::cout << "======== headerComments: " << title << std::endl;
    for ( auto& l : NCC::headerComments( spec, "# " ) )
      std::cout << l << std::endl;
  }

  //As showHeader, but with long lines and middle parts abbreviated, and
  //checking that the warnings take at most ~5000 characters:
  void showHeaderSummary( const char * title, const NCC::CrystalSpec& spec )
  {
    std::cout << "======== headerComments (abbreviated): " << title
              << std::endl;
    const auto ll = NCC::headerComments( spec, "# " );
    std::size_t nch = 0;
    bool inwarnings = false;
    for ( auto i : NC::ncrange( ll.size() ) ) {
      const auto& l = ll[i];
      if ( inwarnings )
        nch += l.size();
      if ( l.find( "WARNINGS were emitted" ) != std::string::npos )
        inwarnings = true;
      if ( i > 25 && i + 5 < ll.size() ) {
        if ( i == 26 )
          std::cout << "<...>" << std::endl;
        continue;
      }
      if ( l.size() > 100 )
        std::cout << l.substr( 0, 60 ) << "<...>"
                  << l.substr( l.size() - 30 ) << std::endl;
      else
        std::cout << l << std::endl;
    }
    std::cout << "<" << ll.size() << " lines, warnings with "
              << nch << " characters>" << std::endl;
    nc_assert_always( nch <= 5100 );
  }

  void showNCMAT( const char * title, const NCC::CrystalSpec& spec,
                  const NCC::CIFLoadCfg& cfg = NCC::CIFLoadCfg() )
  {
    std::cout << "======== writeNCMAT: " << title << std::endl;
    try {
      std::cout << NCC::writeNCMAT( spec, cfg );
    } catch ( NC::Error::BadInput& e ) {
      std::cout << "BadInput: " << e.what() << std::endl;
    }
  }

  constexpr NC::CellParameters cubic4{ 4.0, 4.0, 4.0, 90.0, 90.0, 90.0 };
}

int main()
{
  {
    auto spec = makeSpec( "225", cubic4 );
    spec.sourceMetaData.emplace_back( "name", "al.cif" );
    addRole( spec, { { "Al", 1.0 } }, NC::Vector( 0, 0, 0 ), 4 );
    showNCMAT( "Al with a name", spec );
  }
  {
    //Anonymous, fallback Debye temperatures, atom data and occupancies:
    auto spec = makeSpec( "221", cubic4 );
    addRole( spec, { { "Cs", 1.0 } }, NC::Vector( 0, 0, 0 ), 1, 0.0, 0.5 );
    addRole( spec, { { "Cl", 1.0 } }, NC::Vector( 0.5, 0.5, 0.5 ), 1, 0.0 );
    NCC::CIFLoadCfg cfg;
    cfg.fallbackdt = NC::Temperature{ 123.0 };
    cfg.atomdata.push_back( "Cs 132.9u 5.42fm 3.69b 29b" );
    showNCMAT( "anonymous CsCl", spec, cfg );
    spec.roles.front().displacement = NCC::AtomRole::Displacement{
      0.02, NC::Temperature{ 77.0 } };
    showNCMAT( "one fallback Debye temperature", spec );
  }
  {
    //Cubic setting with a non-cubic cell:
    auto spec = makeSpec( "221", { 4.0, 4.0, 4.1, 90.0, 90.0, 90.0 } );
    addRole( spec, { { "Fe", 1.0 } }, NC::Vector( 0, 0, 0 ), 1 );
    showNCMAT( "non-cubic cell of a cubic setting", spec );
  }
  {
    //Cell lengths written as "!!", uij snapped to the site symmetry:
    auto spec = makeSpec( "139", { 3.0, 3.0, 5.0, 90.0, 90.0, 90.0 } );
    addRole( spec, { { "Ti", 1.0 } }, NC::Vector( 0, 0, 0 ), 2 );
    spec.roles.back().sites.back().uij = NC::UijUtils::Uij{ 0.01, 0.0101,
                                                            0.02, 0.0, 0.0,
                                                            0.0 };
    showNCMAT( "tetragonal a=b", spec );
    spec.setting = NC::SpaceGroup( "47", NC::SpaceGroupParseMode::Strict );
    spec.cell = { 3.0, 5.0, 5.0, 90.0, 90.0, 90.0 };
    spec.roles.back().sites.back().uij.reset();
    showNCMAT( "orthorhombic b=c", spec );
  }
  {
    //A role with a tensor on only one of its sites is written without
    //tensors:
    auto spec = makeSpec( "221", cubic4 );
    addRole( spec, { { "Cs", 1.0 } }, NC::Vector( 0, 0, 0 ), 1 );
    NCC::AtomRole::Site s;
    s.position = NC::Vector( 0.5, 0.5, 0.5 );
    s.multiplicity = 1;
    s.uij = NC::UijUtils::Uij{ 0.01, 0.01, 0.01, 0.0, 0.0, 0.0 };
    spec.roles.back().sites.push_back( std::move( s ) );
    showNCMAT( "role with a tensor on one of two sites", spec );
  }
  {
    //Generic labels X1..X12 in natural order, formula with fractions:
    auto spec = makeSpec( "1", { 3.0, 4.0, 5.0, 80.0, 85.0, 95.0 } );
    for ( int i = 0; i < 12; ++i )
      addRole( spec, { { "Al", 0.5 + 0.01 * i }, { "Cr", 0.5 - 0.01 * i } },
               NC::Vector( 0.05 * i, 0.1, 0.2 ), 1 );
    showNCMAT( "twelve mixed roles in P1", spec );
  }
  {
    //Formula scaling and isotopes:
    auto spec = makeSpec( "221", cubic4 );
    addRole( spec, { { "Cs", 1.0 } }, NC::Vector( 0, 0, 0 ), 1, 0.01, 0.5 );
    addRole( spec, { { "O16", 0.5 }, { "O18", 0.5 } },
             NC::Vector( 0.5, 0.5, 0.5 ), 1, 0.01, 0.75 );
    showHeader( "occupancies and isotopes", spec );
  }
  //Crystal systems:
  for ( auto sg : { "1", "2", "3", "15", "16", "74", "75", "142", "143", "167",
                    "168", "194", "195", "230" } ) {
    auto spec = makeSpec( sg, cubic4 );
    addRole( spec, { { "C", 1.0 } }, NC::Vector( 0, 0, 0 ), 1 );
    std::cout << "SG " << sg << ": " << NCC::headerComments( spec ).front()
              << std::endl;
  }
  {
    //Source descriptions, remappings, notices and warnings:
    auto spec = makeSpec( "225", cubic4 );
    addRole( spec, { { "Al", 1.0 } }, NC::Vector( 0, 0, 0 ), 4 );
    spec.sourceMetaData.emplace_back( "name", "x.cif" );
    spec.sourceMetaData.emplace_back( "pub_title", "A title" );
    spec.sourceMetaData.emplace_back( "cod_id", "1234567" );
    spec.notices.push_back( "With custom remappings: Al -> 0.5 Al 0.5 Cr" );
    spec.notices.push_back( "A short notice." );
    spec.notices.push_back( std::string( "A long notice which needs to be"
                                         " wrapped over several lines, as"
                                         " it goes on and on for quite a"
                                         " while before it ends, with a"
                                         " long word: " ) + std::string( 75,
                                                                         'x' )
                            + " and the end." );
    showHeader( "remapping with a COD id, notices", spec );
    spec.sourceMetaData.clear();
    spec.sourceMetaData.emplace_back( "mp_id", "55" );
    showHeader( "remapping with an MP id", spec );
    spec.sourceMetaData.clear();
    spec.notices.resize( 1 );
    for ( int i = 0; i < 3; ++i )
      spec.warnings.push_back( "A repeated warning." );
    spec.warnings.push_back( "A warning\nover two lines." );
    std::string w = "A very long warning:";
    for ( int i = 0; i < 80; ++i )
      w += " word" + std::to_string( i );
    spec.warnings.push_back( w );
    for ( int i = 0; i < 12; ++i )
      spec.warnings.push_back( "Warning number " + std::to_string( i ) + "." );
    showHeader( "remapping without ids, warnings", spec );
    //Many warnings, cut before exceeding ~5000 characters in total:
    spec.warnings.clear();
    for ( int i = 0; i < 300; ++i )
      spec.warnings.push_back( "Warning number " + std::to_string( i % 200 )
                               + ", with some more words to make it longer"
                               + " than a single line." );
    showHeaderSummary( "many warnings", spec );
    //A single huge warning (with a huge word) is cut to fit:
    spec.warnings.clear();
    spec.warnings.push_back( std::string( 100000, 'x' ) );
    spec.warnings.push_back( "A short warning." );
    showHeaderSummary( "huge first warning", spec );
  }
  return 0;
}
