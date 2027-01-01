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
#include "NCrystal/internal/cif/NCCIFFactVars.hh"
#include "NCrystal/internal/cif/NCCIFToNCMAT.hh"
#include "NCrystal/internal/sgsym/NCStructRefiner.hh"
#include <iostream>

//Tests of CIF::loadCrystal: sites grouped into atom roles (with averaged
//values), remapping, uiso temperatures, refinement with a registered refiner,
//and warnings. Also of the configurations made from CIF variables
//(CIFFactVars).

#define REQUIRE(x) nc_assert_always(x)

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

  NCC::CrystalSpec load( const std::string& data,
                         const NCC::CIFLoadCfg& cfg )
  {
    auto doc = NCC::Document::parse(
      NC::makeSO<const NC::TextData>( NC::RawStrData( std::string( data ) ),
                                      NC::TextData::DataType{ "cif" },
                                      NC::DataSourceName( "test.cif" ) ) );
    return NCC::loadCrystal( doc, cfg );
  }

  void test( const char * descr, const std::string& data,
             const NCC::CIFLoadCfg& cfg )
  {
    std::cout << descr << ":\n";
    try {
      show( load( data, cfg ) );
    } catch ( NC::Error::BadInput& e ) {
      std::cout << "  BadInput: " << e.what() << '\n';
    }
  }

  //As test, also showing the @ATOMOCCUPANCIES and msd lines of the NCMAT
  //data, and checking that the roles do not depend on the order of the
  //sites (all orders of the lines of sites are tried):
  void testMerged( const char * descr, const NC::VectS& sitelines,
                   const NCC::CIFLoadCfg& cfg, const char * sg = "P 1" )
  {
    auto data = [&]( const NC::VectS& lines )
    {
      std::string s;
      for ( auto& l : lines )
        s += l + "\n";
      return cifData( s, "", "4 4 4", sg );
    };
    test( descr, data( sitelines ), cfg );
    const auto spec = load( data( sitelines ), cfg );
    std::istringstream ss( NCC::writeNCMAT( spec, cfg ) );
    std::string line;
    bool inocc = false;
    while ( std::getline( ss, line ) ) {
      if ( !line.empty() && line[0] == '@' )
        inocc = ( line == "@ATOMOCCUPANCIES" );
      if ( inocc || line.find( " msd " ) != std::string::npos )
        std::cout << "  ncmat: " << line << '\n';
    }
    auto rolesStr = []( const NCC::CrystalSpec& c )
    {
      std::ostringstream os;
      for ( auto& r : c.roles ) {
        os << NC::fmt( r.occupancy ) << ' ';
        if ( r.displacement.has_value() )
          os << NC::fmt( r.displacement.value().uiso );
        for ( auto& st : r.sites )
          for ( auto& l : st.sourceLabels )
            os << ' ' << l;
        os << ';';
      }
      return os.str();
    };
    const auto ref = rolesStr( spec );
    auto lines = sitelines;
    std::sort( lines.begin(), lines.end() );
    unsigned norders = 0, nsame = 0;
    do {
      ++norders;
      if ( rolesStr( load( data( lines ), cfg ) ) == ref )
        ++nsame;
    } while ( std::next_permutation( lines.begin(), lines.end() ) );
    std::cout << "  same roles for " << nsame << " of " << norders
              << " orders of the sites\n";
  }

  NCC::CIFLoadCfg defaultCfg()
  {
    NCC::CIFLoadCfg cfg;
    cfg.uisotemp = NC::Temperature{ 300.0 };
    return cfg;
  }
}

namespace {

  //Raw value of a CIF variable (as in cfg-strings):
  using RV = NCC::CIFFactVars::RawValues;
  struct Given {
    const char * name;
    NC::StrView RV::* field;
    std::string val;
  };

  void showCfgs( const char * descr, const NCC::CIFFactVars& vars,
                 const std::vector<Given>& given )
  {
    std::cout << "cfg from CIF variables (" << descr << "):";
    RV raw;
    for ( auto& e : given ) {
      std::cout << " cif." << e.name << "=\"" << e.val << '"';
      raw.*e.field = NC::StrView( e.val );
    }
    std::cout << '\n';
    try {
      auto c = vars.loadCfg( raw );
      const bool perm = ( c.permissive == NCC::CIFPermissive::YES );
      std::cout << "  permissive " << perm
                << ", spacegroup \"" << c.spacegroup << "\", refiner \""
                << c.refiner << "\", tolerances " << NC::fmt( c.tol_symprec )
                << ' ' << NC::fmt( c.tol_uij ) << ' ' << NC::fmt( c.tol_occu )
                << ", nomerge " << c.nomerge << '\n';
      for ( auto& r : c.remap ) {
        std::cout << "  remap " << r.first << " ->";
        for ( auto i : NC::ncrange( r.second.names.size() ) )
          std::cout << ' ' << NC::fmt( r.second.fractions[i] ) << ' '
                    << r.second.names[i];
        std::cout << '\n';
      }
      std::cout << "  uisotemp ";
      if ( c.uisotemp.has_value() )
        std::cout << c.uisotemp.value();
      else
        std::cout << "unset";
      std::cout << ", fallbackdt " << c.fallbackdt << '\n';
      for ( auto& a : c.atomdata )
        std::cout << "  atomdata \"" << a << "\"\n";
    } catch ( NC::Error::BadInput& e ) {
      std::cout << "  BadInput: " << e.what() << '\n';
    }
  }

  void testFactVars()
  {
    NCC::CIFFactVars vars;
    auto t = [&vars]( const char * descr, const std::vector<Given>& given )
    {
      showCfgs( descr, vars, given );
    };
    t( "defaults", {} );
    t( "all set", { { "permissive", &RV::permissive, "true" },
                    { "spacegroup", &RV::spacegroup, " P 62 2@0 0 4 " },
                    { "refiner", &RV::refiner, " spglib " },
                    { "tol_symprec", &RV::tol_symprec, "0.002nm" },
                    { "tol_uij", &RV::tol_uij, "0.05" },
                    { "tol_occu", &RV::tol_occu, "1e-6" },
                    { "nomerge", &RV::nomerge, "1" },
                    { "remap", &RV::remap,
                      "Cs is 0.75 Rb 0.25 K @ Cl is Br" },
                    { "uisotemp", &RV::uisotemp, "20C" },
                    { "fallbackdt", &RV::fallbackdt, "400" },
                    //(sorted by label, the last line of a label wins):
                    { "atomdata", &RV::atomdata,
                      " Si 28.09u 4.1491fm 0.004b 0.171b@Al 27u  1fm 0b 0b"
                      " @Si 28.1u 4.1491fm 0.004b 0.171b" } } );
    t( "spacegroup without origin shift",
       { { "spacegroup", &RV::spacegroup, "F d -3 m:2" } } );
    t( "refiner 0", { { "refiner", &RV::refiner, "0" } } );
    t( "refiner none", { { "refiner", &RV::refiner, "none" } } );
    for ( auto bad : { "", "a:b", "x y" } )
      t( "bad refiner", { { "refiner", &RV::refiner, bad } } );
    for ( auto bad : { "", "@ 0 0 1", "P 1 @", "P 1 @ 0 @ 0", "P 1 (0 0 1)",
                       " P 62 2(0 0 4) ", "P 1 (0 0 1", "P 1 0 0 1)",
                       "P 1 (0 0 1) (0 0 1)", "P 1 ()", "p 3*", "Hall:p 3*",
                       "p 31 2\"", "P 99*", "-p 3* (0 0 1)" } )
      t( "bad spacegroup", { { "spacegroup", &RV::spacegroup, bad } } );
    for ( auto bad : { "0", "0.06", "-1" } )
      t( "bad tolerance", { { "tol_uij", &RV::tol_uij, bad } } );
    for ( auto bad : { "0Aa", "0.6Aa", "0.1nm" } )
      t( "bad tolerance", { { "tol_symprec", &RV::tol_symprec, bad } } );
    for ( auto bad : { "Cs", "Cs is Rb@", "Cs is 0.5 Rb", "Cs is Xx" } )
      t( "bad remap", { { "remap", &RV::remap, bad } } );
    for ( auto bad : { "a@@b", "", "Si", "Si is Al", "Si 28.09 0fm 0b 0b",
                       "Xx 1u 1fm 0b 0b" } )
      t( "bad atomdata", { { "atomdata", &RV::atomdata, bad } } );
    t( "bad uisotemp", { { "uisotemp", &RV::uisotemp, "-300C" } } );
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
    cfg.remap.emplace_back( "Cs", NC::AtomUtils::AtomComposition() );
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
    //Grouping of sites into roles (P1 sites, without the symmetry search,
    //are grouped by their values only), and averaged values:
    auto cfg = defaultCfg();
    cfg.tol_symprec = 0.0;
    //(each value within the tolerance of the next, but not of all):
    const NC::VectS chain{ "A1 Al 0.1 0.1 0.1 0.5 0.01",
                       "A2 Al 0.2 0.2 0.2 0.5004 0.01",
                       "A3 Al 0.3 0.3 0.3 0.5009 0.01" };
    testMerged( "chain of occupancies (split at the largest gap)", chain, cfg );
    const NC::VectS chain2{ "A1 Al 0.1 0.1 0.1 0.5 0.01",
                        "A2 Al 0.2 0.2 0.2 0.5005 0.01",
                        "A3 Al 0.3 0.3 0.3 0.5007 0.01" };
    testMerged( "chain of occupancies (split at another gap)", chain2, cfg );
    const NC::VectS chainu{ "A1 Al 0.1 0.1 0.1 1 0.01",
                        "A2 Al 0.2 0.2 0.2 1 0.010006",
                        "A3 Al 0.3 0.3 0.3 1 0.010012",
                        "A4 Al 0.4 0.4 0.4 1 0.010014" };
    testMerged( "chain of uiso values", chainu, cfg );
    const NC::VectS same3{ "A1 Al 0.1 0.1 0.1 0.35 0.01",
                       "A2 Al 0.2 0.2 0.2 0.35 0.01",
                       "A3 Al 0.3 0.3 0.3 0.35 0.01" };
    testMerged( "identical values (kept exactly)", same3, cfg );
    auto cfg2 = defaultCfg();
    cfg2.tol_symprec = 0.0;
    cfg2.nomerge = true;
    testMerged( "chain of occupancies without merging", chain, cfg2 );
    //(the occupancy weighted by positions, the uiso by atoms):
    testMerged( "sites with 1 and 3 positions",
                { "A1 Al 0 0 0 1 0.01", "A2 Al 0.5 0 0 0.9996 0.010008" },
                defaultCfg(), "P m -3 m" );
    //Refiner joining all atoms of each composition into one site (of the
    //multiplicity of all their positions) in Im-3m:
    NC::registerStructureRefiner(
      "test_join",
      []( const NC::RefinableStructure& s, const std::string& )
      {
        NC::RefinementResult r;
        r.cell = s.cell;
        r.setting = NC::SpaceGroup( "229", NC::SpaceGroupParseMode::Strict )
          .settingIdx();
        for ( auto i : NC::ncrange( s.atoms.size() ) ) {
          auto it = std::find_if( r.sites.begin(), r.sites.end(),
                                  [&]( const NC::RefinementResult::Site& e )
                                  {
                                    return ( s.atoms[e.sourceAtoms.front()].tag
                                             == s.atoms[i].tag );
                                  } );
          if ( it == r.sites.end() ) {
            r.sites.emplace_back();
            it = std::prev( r.sites.end() );
          }
          for ( auto& p : s.positions ) {
            if ( p.atom_idx != i )
              continue;
            if ( !it->multiplicity )
              it->position = p.xyz;
            ++it->multiplicity;
          }
          it->sourceAtoms.push_back( static_cast<unsigned>( i ) );
        }
        return r;
      } );
    cfg = defaultCfg();
    cfg.refiner = "test_join";
    test( "two atoms joined by a refiner",
          cifData( "Fe1 Fe 0 0 0 1 0.01\n"
                   "Fe2 Fe 0.5 0.5 0.5 0.9996 0.010004\n" ),
          cfg );
    //Chemical formula checks (proportions within the rounding errors of the
    //formula plus 2%, isotopes as their elements, before any remapping, and
    //a specific message if only the hydrogen is missing):
    cfg = defaultCfg();
    cfg.tol_symprec = 0.0;
    auto pcfg = defaultCfg();
    pcfg.tol_symprec = 0.0;
    pcfg.permissive = NCC::CIFPermissive::YES;
    const std::string al2o3 = ( "Al1 Al 0.1 0.1 0.1 1 0.01\n"
                                "Al2 Al 0.2 0.2 0.2 1 0.01\n"
                                "O1 O 0.3 0.3 0.3 1 0.01\n"
                                "O2 O 0.4 0.4 0.4 1 0.01\n"
                                "O3 O 0.5 0.5 0.5 1 0.01\n" );
    auto withFormula = [&al2o3]( const char * f, const char * block = "test",
                                 const std::string& sites = "" )
    {
      auto d = cifData( sites.empty() ? al2o3 : sites,
                        std::string( "_chemical_formula_sum '" ) + f + "'\n" );
      return "data_" + std::string( block ) + d.substr( 9 );
    };
    for ( auto f : { "Al2 O3", "Al4O6", "O3 Al2", "Al2 O3.02", "Xq2",
                     "Al2 O3.1", "Al2 O3.10", "Al2 O3.07", "Al2.00 O3.07",
                     "Al2.0 O3.07", "Al2 O4", "Al2 Cr O3", "Al O",
                     "Al2 H2 O3", "Al2 D O3", "Al2 H D O3", "Al2 T H D O3",
                     "Al2 H2 O4" } ) {
      const std::string descr = std::string( "formula \"" ) + f + "\"";
      test( descr.c_str(), withFormula( f ), cfg );
    }
    test( "formula \"Al2 O4\" (permissive)", withFormula( "Al2 O4" ),
          pcfg );
    test( "formula \"Al2 H2 O3\" (permissive)", withFormula( "Al2 H2 O3" ),
          pcfg );
    const std::string d2o = ( "D1 D 0.1 0.1 0.1 1 0.01\n"
                              "D2 D 0.2 0.2 0.2 1 0.01\n"
                              "O1 O 0.3 0.3 0.3 1 0.01\n" );
    test( "formula \"H2 O\" with D sites",
          withFormula( "H2 O", "test", d2o ), cfg );
    const std::string brass = ( "Cu1 Cu 0 0 0 0.92 0.01\n"
                                "Zn1 Zn 0 0 0 0.08 0.01\n" );
    test( "formula \"Cu0.92 Zn0.08\" of a mixed site",
          withFormula( "Cu0.92 Zn0.08", "test", brass ), cfg );
    test( "formula \"Cu Zn\" of a mixed site (ignoring the occupancies)",
          withFormula( "Cu Zn", "test", brass ), cfg );
    test( "the same in block data_image0 (as written by ASE)",
          withFormula( "Cu Zn", "image0", brass ), cfg );
    test( "the same in block data_image0x",
          withFormula( "Cu Zn", "image0x", brass ), cfg );
    std::string al2o3half = al2o3;
    al2o3half.replace( al2o3half.find( " 1 0.01" ), 7, " 0.5 0.01" );
    test( "formula \"Al2 O3\" with an Al site half occupied",
          withFormula( "Al2 O3", "image12", al2o3half ), cfg );
    test( "formula \"Al1.5 O3\" with an Al site half occupied",
          withFormula( "Al1.5 O3", "test", al2o3half ), cfg );
    cfg.remap.emplace_back( "Al", NC::AtomUtils::AtomComposition() );
    cfg.remap.back().second.names.push_back( "Cr" );
    cfg.remap.back().second.fractions.push_back( 1.0 );
    test( "formula \"Al2 O3\" with Al remapped to Cr",
          withFormula( "Al2 O3" ), cfg );
    //Many sites, which must be fast (not comparing all pairs): identical
    //ones, and ones with distinct occupancies:
    for ( int distinct : { 0, 1 } ) {
      const int n = 3000;
      std::ostringstream ss;
      for ( auto i : NC::ncrange( n ) )
        ss << "A" << i << " Al " << NC::fmt( ( i % 59 ) / 59.0 ) << ' '
           << NC::fmt( ( i % 61 ) / 61.0 ) << ' '
           << NC::fmt( ( i % 67 ) / 67.0 ) << ' '
           << NC::fmt( distinct ? std::pow( 1.0011, -i ) : 1.0 )
           << " 0.01\n";
      cfg = defaultCfg();
      cfg.tol_symprec = 0.0;
      const auto spec = load( cifData( ss.str(), "", "100 100 100" ), cfg );
      std::cout << n << ( distinct ? " sites with distinct occupancies"
                          : " identical sites" )
                << ", number of roles: " << spec.roles.size() << '\n';
    }
    //Atoms with 1 and 2 positions in P4/mmm joined into one orbit of the
    //higher symmetry Pm-3m (the uiso weighted by the positions):
    test( "atoms joined by the higher symmetry",
          cifData( "Al1 Al 0 0 0 1 0.01\nO1 O 0.5 0.5 0 1 0.01\n"
                   "O2 O 0 0.5 0.5 1 0.010006\n", "", "4 4 4",
                   "P 4/m m m" ),
          defaultCfg() );
  }
  {
    //P1 structure (no symmetry):
    const std::string p1 = ( "A1 Al 0.1 0.2 0.3 1 0.01\n"
                             "A2 Al 0.4 0.15 0.7 1 0.01\n" );
    test( "P1 structure", cifData( p1 ), defaultCfg() );
  }
  {
    //Dotted names of the current dictionaries (as written by e.g.
    //EasyDiffraction), giving the same as the names they replace:
    const std::string cell = ( " 4.05\n_cell.length_b 4.05\n"
                               "_cell.length_c 4.05\n_cell.angle_alpha 90\n"
                               "_cell.angle_beta 90\n_cell.angle_gamma 90\n" );
    const std::string dotted = (
      "data_al\n_cell.length_a" + cell +
      "_space_group.name_H-M_alt 'F m -3 m'\n"
      "_space_group.IT_coordinate_system_code 1\n"
      "_diffrn.ambient_temperature 250\n"
      "loop_\n_atom_site.label\n_atom_site.type_symbol\n"
      "_atom_site.fract_x\n_atom_site.fract_y\n_atom_site.fract_z\n"
      "_atom_site.Wyckoff_symbol\n_atom_site.occupancy\n"
      "_atom_site.ADP_type\n_atom_site.B_iso_or_equiv\n"
      "Al Al 0 0 0 a 1 Biso 0.5\n" );
    std::string plain = dotted;
    for ( auto& c : plain )
      if ( c == '.' && ( &c == &plain[0] || std::isalpha( *( &c - 1 ) ) )
           && std::isalpha( *( &c + 1 ) ) )
        c = '_';
    REQUIRE( plain != dotted
             && plain.find( "_cell_length_a 4.05" ) != std::string::npos
             && plain.find( "Biso 0.5" ) != std::string::npos );
    test( "dotted names", dotted, defaultCfg() );
    {
      const auto c1 = load( dotted, defaultCfg() );
      const auto c2 = load( plain, defaultCfg() );
      //(except for the temperature tag named as written in the comments):
      auto t2 = NCC::writeNCMAT( c2, defaultCfg() );
      const std::string ta = "_diffrn_ambient_temperature";
      REQUIRE( t2.find( ta ) != std::string::npos );
      t2.replace( t2.find( ta ), ta.size(), "_diffrn.ambient_temperature" );
      REQUIRE( NCC::writeNCMAT( c1, defaultCfg() ) == t2 );
      for ( std::string alias : { "_symmetry.space_group_name_H-M",
                                  "_symmetry_space_group_name_H-M" } ) {
        std::string other = dotted;
        const std::string hm = "_space_group.name_H-M_alt";
        other.replace( other.find( hm ), hm.size(), alias );
        REQUIRE( NCC::writeNCMAT( load( other, defaultCfg() ), defaultCfg() )
                 == NCC::writeNCMAT( c1, defaultCfg() ) );
      }
    }
    {
      //The same as CIF 2.0 data, with its forms of quoted values:
      std::string v2 = "\xef\xbb\xbf#\\#CIF_2.0\n# \xc3\x85\n" + dotted;
      const std::string hm = "'F m -3 m'";
      v2.replace( v2.find( hm ), hm.size(), "\"\"\"F m -3 m\"\"\"" );
      v2.replace( v2.find( "Al Al 0" ), 7, "'''Al''' \"Al\" 0" );
      v2 += "_cell.vector_a [4.05 0 0]\n_x.y {'a':1}\n";
      REQUIRE( NCC::writeNCMAT( load( v2, defaultCfg() ), defaultCfg() )
               == NCC::writeNCMAT( load( dotted, defaultCfg() ),
                                   defaultCfg() ) );
      //Lists and tables are not supported as values of items which are used:
      std::string lst = "#\\#CIF_2.0\n" + dotted;
      lst.replace( lst.find( " 4.05" ), 5, " [4.05]" );
      test( "list value", lst, defaultCfg() );
    }
    {
      //Bytes which are not UTF-8 text in CIF 1.1 data:
      std::string latin1 = plain + "_publ_author_name 'M\xfcller, A.'\n";
      test( "replaced bytes", latin1, defaultCfg() );
    }
    //An item under both names:
    test( "both names", dotted + "\n_cell_length_a 4.05\n", defaultCfg() );
    //Sites of macromolecular mmCIF data (Cartesian coordinates) need their
    //residue columns:
    test( "Cartesian coordinates without residues",
          "data_x\n_cell.length_a" + cell + "_symmetry.space_group_name_H-M"
          " 'P 1'\nloop_\n_atom_site.id\n_atom_site.type_symbol\n"
          "_atom_site.label_atom_id\n_atom_site.Cartn_x\n"
          "_atom_site.Cartn_y\n_atom_site.Cartn_z\n1 N N 1.0 2.0 3.0\n",
          defaultCfg() );
  }
  {
    //The setting code (_space_group_IT_coordinate_system_code):
    const std::string si = "Si1 Si 0.125 0.125 0.125 1 0.005\n";
    const std::string cs = "Cs1 Cs 0 0 0 1 0.02\nCl1 Cl 0.5 0.5 0.5 1 0.02\n";
    const std::string x = "X1 Al 0.1 0.2 0.3 1 0.01\n";
    const std::string dot = "_space_group.IT_coordinate_system_code ";
    const std::string old = "_space_group_IT_coordinate_system_code ";
    //(no symmetry search, which would find higher symmetry for some):
    auto cfg = defaultCfg();
    cfg.tol_symprec = 0.0;
    auto pcfg = defaultCfg();
    pcfg.tol_symprec = 0.0;
    pcfg.permissive = NCC::CIFPermissive::YES;
    auto t = [&]( const char * descr, const std::string& sites,
                  const std::string& extra, const char * abc, const char * sg,
                  const char * gamma = "90", bool perm = false )
    {
      const auto d = cifData( sites, extra, abc, sg, gamma );
      if ( perm )
        test( descr, d, pcfg );
      else
        test( descr, d, cfg );
    };
    t( "code 2 decides", si, dot + "2\n", "5.4 5.4 5.4", "F d -3 m" );
    t( "code 1 decides", si, old + "'1'\n", "5.4 5.4 5.4", "F d -3 m" );
    t( "code ?", si, dot + "?\n", "5.4 5.4 5.4", "F d -3 m" );
    t( "code fits neither", si, dot + "3\n", "5.4 5.4 5.4", "F d -3 m" );
    t( "code fits neither (permissive)", si, dot + "h\n", "5.4 5.4 5.4",
       "F d -3 m", "90", true );
    t( "code fits both", x, dot + "abc\n", "4 5 6", "P n n n" );
    t( "code fits one", x, dot + "2ABC\n", "4 5 6", "P n n n" );
    t( "number and code only", si, dot + "2\n_space_group_IT_number 227\n",
       "5.4 5.4 5.4", "?" );
    {
      auto ocfg = defaultCfg();
      ocfg.spacegroup = "227:1";
      test( "code ignored with spacegroup option",
            cifData( si, dot + "2\n", "5.4 5.4 5.4", "F d -3 m" ), ocfg );
    }
    t( "redundant code 1", cs, dot + "1\n", "4 4 4", "P m -3 m" );
    t( "contradicting code 2", cs, dot + "2\n", "4 4 4", "P m -3 m" );
    t( "contradicting code 2 (permissive)", cs, dot + "2\n", "4 4 4",
       "P m -3 m", "90", true );
    t( "code H with hexagonal axes", x, dot + "H\n", "5 5 7", "R -3", "120" );
    t( "code R with hexagonal axes", x, dot + "R\n", "5 5 7", "R -3", "120" );
    t( "redundant code h", x, dot + "h\n", "5 5 7", "P -3", "120" );
    t( "monoclinic code b1", x, dot + "b1\n", "4 5 6", "P 1 2 1" );
    t( "monoclinic code b2", x, dot + "b2\n", "4 5 6", "P 1 21/c 1" );
  }
  testFactVars();
  return 0;
}
