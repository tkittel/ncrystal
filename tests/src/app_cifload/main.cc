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
#include "NCrystal/internal/sgsym/NCStructRefiner.hh"
#include <iostream>

//Tests of CIF::loadCrystal: sites grouped into atom roles, remapping, uiso
//temperatures, refinement with a registered refiner, and warnings.

namespace NC = NCrystal;
namespace NCC = NCrystal::CIF;

namespace {

  std::string cifData( const std::string& sites, const std::string& extra = "",
                       const char * cellabc = "4 4 4",
                       const char * sg = "P 1", const char * gamma = "90" )
  {
    std::string abc( cellabc );
    std::istringstream ss( abc );
    std::string a, b, c;
    ss >> a >> b >> c;
    return ( "data_test\n_cell_length_a " + a + "\n_cell_length_b " + b
             + "\n_cell_length_c " + c + "\n_cell_angle_alpha 90\n"
             "_cell_angle_beta 90\n_cell_angle_gamma " + gamma + "\n"
             "_symmetry_space_group_name_H-M '" + sg + "'\n" + extra
             + "loop_\n_atom_site_label\n_atom_site_type_symbol\n"
             "_atom_site_fract_x\n_atom_site_fract_y\n_atom_site_fract_z\n"
             "_atom_site_occupancy\n_atom_site_U_iso_or_equiv\n" + sites );
  }

  void show( const NCC::CrystalSpec& c )
  {
    std::cout << "  setting " << c.setting.toString() << ", cell "
              << NC::fmt( c.cell.a ) << ' ' << NC::fmt( c.cell.b ) << ' '
              << NC::fmt( c.cell.c ) << ' ' << NC::fmt( c.cell.alpha ) << ' '
              << NC::fmt( c.cell.beta ) << ' ' << NC::fmt( c.cell.gamma )
              << '\n';
    for ( auto& r : c.roles ) {
      std::cout << "  role";
      for ( auto i : NC::ncrange( r.composition.names.size() ) )
        std::cout << ' ' << NC::fmt( r.composition.fractions[i] ) << ' '
                  << r.composition.names[i];
      std::cout << ", occupancy " << NC::fmt( r.occupancy );
      if ( r.displacement.has_value() )
        std::cout << ", uiso " << NC::fmt( r.displacement.value().uiso )
                  << " at " << r.displacement.value().temperature;
      std::cout << '\n';
      for ( auto& s : r.sites ) {
        std::cout << "    site " << NC::fmt( s.position[0] ) << ' '
                  << NC::fmt( s.position[1] ) << ' '
                  << NC::fmt( s.position[2] ) << " (multiplicity "
                  << s.multiplicity << ( s.uij.has_value() ? ", uij" : "" )
                  << ") from";
        for ( auto& l : s.sourceLabels )
          std::cout << ' ' << l;
        std::cout << '\n';
      }
    }
    for ( auto& e : c.sourceMetaData )
      std::cout << "  metadata " << e.first << ": " << e.second << '\n';
    for ( auto& n : c.notices )
      std::cout << "  notice: " << n << '\n';
    for ( auto& w : c.warnings )
      std::cout << "  warning: " << w << '\n';
  }

  void test( const char * descr, const std::string& data,
             const NCC::CIFLoadCfg& cfg )
  {
    std::cout << descr << ":\n";
    auto doc = NCC::Document::parse(
      NC::makeSO<const NC::TextData>( NC::RawStrData( std::string( data ) ),
                                      NC::TextData::DataType{ "cif" },
                                      NC::DataSourceName( "test.cif" ) ) );
    try {
      show( NCC::loadCrystal( doc, cfg ) );
    } catch ( NC::Error::BadInput& e ) {
      std::cout << "  BadInput: " << e.what() << '\n';
    }
  }

  NCC::CIFLoadCfg defaultCfg()
  {
    NCC::CIFLoadCfg cfg;
    cfg.uisotemp = NC::Temperature{ 300.0 };
    return cfg;
  }
}

int main()
{
  const std::string temp = "_diffrn_ambient_temperature 100(2)\n";
  {
    //bcc Fe with two Fe sites at the same positions, with and without
    //merging of equivalent sites:
    const std::string fe = ( "Fe1 Fe 0 0 0 0.6 0.01\nFe2 Fe 0 0 0 0.4 0.01\n"
                             "Fe3 Fe 0.5 0.5 0.5 1 0.01\n" );
    auto cfg = defaultCfg();
    test( "bcc Fe (two sites at the same positions)", cifData( fe ), cfg );
    cfg.nomerge = true;
    test( "bcc Fe without merging (sg 229 found, one orbit)",
          cifData( fe ), cfg );
    cfg = defaultCfg();
    cfg.tol_symprec = 0.0;
    cfg.nomerge = true;
    test( "bcc Fe without merging or symmetry search (P1)",
          cifData( fe ), cfg );
  }
  {
    //CsCl type, two roles:
    const std::string cscl = ( "Cs1 Cs 0 0 0 1 0.02\n"
                               "Cl1 Cl 0.5 0.5 0.5 1 0.015\n" );
    test( "CsCl (sg 221 found)", cifData( cscl ), defaultCfg() );
    auto cfg = defaultCfg();
    cfg.remap.emplace_back( "Cs", NC::AtomComposition() );
    cfg.remap.back().second.names.push_back( "Rb" );
    cfg.remap.back().second.names.push_back( "K" );
    cfg.remap.back().second.fractions.push_back( 0.75 );
    cfg.remap.back().second.fractions.push_back( 0.25 );
    test( "CsCl with Cs remapped", cifData( cscl ), cfg );
    cfg = NCC::CIFLoadCfg();
    test( "CsCl, uiso temperature from the CIF data",
          cifData( cscl, temp ), cfg );
    test( "CsCl, no uiso temperature in the CIF data", cifData( cscl ), cfg );
    cfg.permissive = NCC::CIFPermissive::YES;
    test( "CsCl, no uiso temperature in the CIF data (permissive)",
          cifData( cscl ), cfg );
  }
  {
    //Mixed site:
    const std::string mixed = ( "Al1 Al 0 0 0 0.75 0.01\n"
                                "Cr1 Cr 0 0 0 0.25 0.01\n"
                                "O1 O 0.5 0.5 0.5 0.9 0.01\n" );
    test( "mixed Al/Cr site", cifData( mixed, temp ), defaultCfg() );
  }
  {
    //Refinement with test refiners (returning each input atom as one site,
    //in the setting given by their names), and errors:
    for ( auto sgno : { "221", "191", "123" } ) {
      const std::string sgstr = sgno;
      NC::registerStructureRefiner(
        "test_sg" + sgstr,
        [sgstr]( const NC::RefinableStructure& s, const std::string& options )
        {
          NC::RefinementResult r;
          r.cell = s.cell;
          const NC::SpaceGroup sg( sgstr, NC::SpaceGroupParseMode::Strict );
          r.setting = sg.settingIdx();
          for ( auto i : NC::ncrange( s.atoms.size() ) ) {
            NC::RefinementResult::Site site;
            for ( auto& p : s.positions ) {
              if ( p.atom_idx != i )
                continue;
              if ( !site.multiplicity ) {
                site.position = p.xyz;
                site.uij = p.uij;
              }
              ++site.multiplicity;
            }
            site.sourceAtoms.push_back( static_cast<unsigned>( i ) );
            r.sites.push_back( std::move( site ) );
          }
          r.warnings.push_back( "options \"" + options + "\"" );
          return r;
        } );
    }
    const std::string cscl = ( "Cs1 Cs 0 0 0 1 0.02\n"
                               "Cl1 Cl 0.5 0.5 0.5 1 0.015\n" );
    auto cfg = defaultCfg();
    cfg.refiner = "test_sg221";
    test( "CsCl refined by a test refiner", cifData( cscl ), cfg );
    cfg.permissive = NCC::CIFPermissive::YES;
    cfg.tol_uij = 0.002;
    test( "CsCl refined by a test refiner (other options)", cifData( cscl ),
          cfg );
    cfg = defaultCfg();
    //(gamma=121 does not fit the hexagonal space group 191):
    const std::string hex = ( "Cs1 Cs 0 0 0 1 0.02\n"
                              "Cl1 Cl 0 0 0.5 1 0.015\n" );
    cfg.refiner = "test_sg191";
    test( "cell misfitting P 6/m m m, refined (to P 6/m m m)",
          cifData( hex, "", "4 4 4", "P 6/m m m", "121" ), cfg );
    cfg.refiner = "test_sg123";
    test( "cell misfitting P 6/m m m, refined (to another space group)",
          cifData( hex, "", "4 4 4", "P 6/m m m", "121" ), cfg );
    //((0,0,1/2) has multiplicity 3 in Pm-3m, not 1):
    cfg.refiner = "test_sg221";
    test( "refiner output with a wrong multiplicity",
          cifData( hex, "", "4 4 4", "P 6/m m m", "121" ), cfg );
    cfg.refiner = "unknown";
    test( "unknown refiner", cifData( cscl ), cfg );
    cfg.refiner = "none";
    test( "cell misfitting P 6/m m m without refinement",
          cifData( hex, "", "4 4 4", "P 6/m m m", "121" ), cfg );
  }
  {
    //P1 structure (no symmetry):
    const std::string p1 = ( "A1 Al 0.1 0.2 0.3 1 0.01\n"
                             "A2 Al 0.4 0.15 0.7 1 0.01\n" );
    test( "P1 structure", cifData( p1 ), defaultCfg() );
  }
  return 0;
}
