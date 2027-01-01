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

#include "NCrystal/interfaces/NCAtomData.hh"
#include "NCrystal/internal/atomdb/NCAtomDB.hh"
#include "NCrystal/internal/utils/NCAtomUtils.hh"
#include "NCrystal/internal/utils/NCMath.hh"
#include <iostream>
namespace NC = NCrystal;

//Copying the pointer to the components would free them twice:
static_assert( !std::is_copy_constructible<NC::AtomData>::value
               && !std::is_move_constructible<NC::AtomData>::value
               && !std::is_copy_assignable<NC::AtomData>::value
               && !std::is_move_assignable<NC::AtomData>::value, "" );

namespace {
  //Natural abundances must add up to 1, and give the values of the natural
  //elements which are derived from isotopes or the other way around:
  void testNaturalAbundances()
  {
    namespace DB = NC::AtomDB;
    const auto entries = DB::getAllEntries();
    for ( auto& elem : entries ) {
      const auto Z = elem.first;
      if ( elem.second )
        continue;
      nc_assert_always( DB::getNaturalAbundance( Z, 0 ) == 0.0 );
      NC::StableSum sum, mass, scatlen, absxs;
      for ( auto& iso : entries ) {
        if ( iso.first != Z || !iso.second )
          continue;
        const double w = DB::getNaturalAbundance( Z, iso.second );
        nc_assert_always( w >= 0.0 && w <= 1.0 );
        auto ad = DB::getIsotope( Z, iso.second );
        sum.add( w );
        mass.add( w*ad->averageMassAMU().dbl() );
        scatlen.add( w*ad->coherentScatLenFM() );
        absxs.add( w*ad->captureXS().dbl() );
      }
      auto ad = DB::getNaturalElement( Z );
      nc_assert_always( NC::floateq( sum.sum(), 1.0, 1e-7, 0.0 ) );
      nc_assert_always( NC::floateq( mass.sum(), ad->averageMassAMU().dbl(),
                                     1e-7, 0.0 ) );
      if ( NC::isOneOf( Z, 36u, 44u, 54u, 80u ) )//Kr, Ru, Xe, Hg
        nc_assert_always( NC::floateq( scatlen.sum(), ad->coherentScatLenFM(),
                                       1e-3, 0.0 ) );
      if ( NC::isOneOf( Z, 2u, 3u, 5u ) )//He, Li, B
        nc_assert_always( NC::floateq( absxs.sum(), ad->captureXS().dbl(),
                                       1e-3, 0.0 ) );
    }
    nc_assert_always( DB::getNaturalAbundance( 5, 10 ) == 0.199 );
    nc_assert_always( DB::getNaturalAbundance( 43, 99 ) == 1.0 );
    nc_assert_always( DB::getNaturalAbundance( 1, 3 ) == 0.0 );
    nc_assert_always( DB::getNaturalAbundance( 5, 12 ) == 0.0 );//not in DB
    nc_assert_always( DB::getNaturalAbundance( 0, 0 ) == 0.0 );//invalid
  }
}

int main()
{
  testNaturalAbundances();

  auto H_direct = std::make_shared<NC::AtomData>( NC::SigmaBound{80.26}, NC::AtomData::ScatLenFM{-3.7390}, NC::SigmaAbsorption{0.3326}, NC::AtomMass{1.007825032241}, 1 );
  auto H1 = std::make_shared<NC::AtomData>( NC::SigmaBound{80.27}, NC::AtomData::ScatLenFM{-3.7406}, NC::SigmaAbsorption{0.3326}, NC::AtomMass{1.0078}, 1, 1 );
  auto H2 = std::make_shared<NC::AtomData>( NC::SigmaBound{2.05}, NC::AtomData::ScatLenFM{6.671}, NC::SigmaAbsorption{0.000519}, NC::AtomMass{2.01410177811}, 1, 2 );
  auto H3 = std::make_shared<NC::AtomData>( NC::SigmaBound{0.14}, NC::AtomData::ScatLenFM{4.792}, NC::SigmaAbsorption{0.0}, NC::AtomMass{3.01604928199}, 1, 3 );
  std::cout<< *H1<<std::endl;
  std::cout<< *H2<<std::endl;
  std::cout<< *H3<<std::endl;

  auto H_composed = std::make_shared<NC::AtomData>( NC::AtomData::ComponentList{ {0.99985,H1}, {0.00015,H2} } );
  std::cout<< *H_composed<<std::endl;
  std::cout<< *H_direct<<std::endl;

  auto Ti_direct = std::make_shared<NC::AtomData>( NC::SigmaBound{2.87}, NC::AtomData::ScatLenFM{-3.438}, NC::SigmaAbsorption{6.09}, NC::AtomMass{47.867}, 22 );
  auto Ti46 = std::make_shared<NC::AtomData>( NC::SigmaBound{0.0}, NC::AtomData::ScatLenFM{4.93}, NC::SigmaAbsorption{0.59}, NC::AtomMass{45.9526316}, 22, 46 );
  auto Ti47 = std::make_shared<NC::AtomData>( NC::SigmaBound{1.5}, NC::AtomData::ScatLenFM{3.63}, NC::SigmaAbsorption{1.7}, NC::AtomMass{46.9517631}, 22, 47 );
  auto Ti48 = std::make_shared<NC::AtomData>( NC::SigmaBound{0.}, NC::AtomData::ScatLenFM{-6.08}, NC::SigmaAbsorption{7.84}, NC::AtomMass{47.9479463}, 22, 48 );
  auto Ti49 = std::make_shared<NC::AtomData>( NC::SigmaBound{3.3}, NC::AtomData::ScatLenFM{1.04}, NC::SigmaAbsorption{2.2}, NC::AtomMass{48.9478700}, 22, 49 );
  auto Ti50 = std::make_shared<NC::AtomData>( NC::SigmaBound{0.}, NC::AtomData::ScatLenFM{6.18}, NC::SigmaAbsorption{0.179}, NC::AtomMass{49.9447912}, 22, 50 );
  auto Ti_composed = std::make_shared<NC::AtomData>( NC::AtomData::ComponentList{ {0.082,Ti46},
                                                                                  {0.074,Ti47},
                                                                                  {0.738,Ti48},
                                                                                  {0.054,Ti49},
                                                                                  {0.052,Ti50} } );
  std::cout<<*Ti46<<std::endl;
  std::cout<<*Ti47<<std::endl;
  std::cout<<*Ti48<<std::endl;
  std::cout<<*Ti49<<std::endl;
  std::cout<<*Ti50<<std::endl;
  std::cout<<*Ti_direct<<std::endl;
  std::cout<<*Ti_composed<<std::endl;

  std::cout << *NC::AtomDB::getNaturalElement( 1 ) << std::endl;
  std::cout << *NC::AtomDB::getNaturalElement( 2 ) << std::endl;
  std::cout << *NC::AtomDB::getNaturalElement( 3 ) << std::endl;
  std::cout << *NC::AtomDB::getNaturalElement( "H" ) << std::endl;
  std::cout << *NC::AtomDB::getNaturalElement( "He" ) << std::endl;
  std::cout << *NC::AtomDB::getNaturalElement( "Li" ) << std::endl;
  std::cout << *NC::AtomDB::getIsotope( 1, 2 ) << std::endl;
  std::cout << *NC::AtomDB::getIsotope( "H2" ) << std::endl;
  std::cout << *NC::AtomDB::getIsotope( "D" ) << std::endl;
  std::cout <<"--------------------------------------------------------------------"<<std::endl;
  for (auto za : NC::AtomDB::getAllEntries()) {
    if (za.second==0)
      std::cout << *NC::AtomDB::getNaturalElement( za.first ) << std::endl;
    else
      std::cout << *NC::AtomDB::getIsotope( za.first, za.second ) << std::endl;
  }

  //chem forms:
  auto testChemForm = [](const char* cf_str)
  {
    std::cout<<"Try decoding chem form \""<<cf_str<<"\""<<std::endl;
    auto cf = NC::AtomUtils::tryDecodeSimpleChemicalFormula( cf_str );
    if (!cf.has_value()) {
      std::cout<<"  -> Decoding failed!!"<<std::endl;
    } else {
      for ( auto& n_smb : cf.value() ) {
        nc_assert_always(n_smb.second.isElement());
        std::cout<<"  -> Got "<<n_smb.first<<" * "<<NC::AtomUtils::elementZToName(n_smb.second.Z())<<std::endl;
      }
    }
    return cf;
  };
  testChemForm("Al2O3");
  testChemForm("  \t Al2O3");
  testChemForm("Al2 O3");
  testChemForm("Al  2O 3   ");
  testChemForm("Al  2O2 3   ");
  testChemForm("Al");
  testChemForm("H2O");
  testChemForm("Bg4");
  testChemForm("Be4");
  testChemForm("2H");
  testChemForm("Na3Al1OBe2");
  testChemForm("N a3Al1OBe2");
  testChemForm("Na3Al1O'Be2");
  testChemForm("H0O");
  testChemForm("H02O");
  testChemForm("H102O");
  testChemForm("H2OH3");
  {
    auto cf = NC::AtomUtils::tryDecodeSimpleChemicalFormula( "H2OH3" );
    nc_assert_always( cf.has_value() && cf.value().size() == 2 );
  }


  auto cf_h2o = testChemForm("H2O");
  auto cf_oh2 = testChemForm("OH2");
  nc_assert_always( cf_h2o == cf_oh2);
  //Not simple formulas (but general ones, see below):
  testChemForm("Al1.0");
  testChemForm("D2O");
  testChemForm("C60.5 H57");

  //General formulas (fractional counts, isotope aliases D and T), with the
  //rounding errors of the counts (shown if nonzero):
  for ( const char * s : { "Al2O3", "C60.5 H57 Cl Ir4", "Cu0.92 Zn.08",
                           "D2O", "T", "H2 O", " Fe ", "Al1.0", "Al2.", "Al0",
                           "Al0.0", "Al1..2", "Al.", "X2", "Xx", "al2", "",
                           "Al2 (O3)", "H1e2", "Fe1000000001",
                           "Al2.000 O3.05 Cr0.0005" } ) {
    std::cout << "General chem form \"" << s << "\":";
    NC::VectD rounding{ 99.0 };
    auto t = NC::AtomUtils::tryDecodeChemicalFormula( s, rounding );
    const auto t2 = NC::AtomUtils::tryDecodeChemicalFormula( s );
    nc_assert_always( t.has_value() == t2.has_value() );
    if ( !t.has_value() ) {
      std::cout << " invalid";
    } else {
      nc_assert_always( t.value() == t2.value() );
      nc_assert_always( rounding.size() == t.value().size() );
      for ( auto i : NC::ncrange( t.value().size() ) ) {
        auto& e = t.value()[i];
        std::cout << " " << NC::fmt( e.first );
        if ( rounding[i] )
          std::cout << "+-" << NC::fmt( rounding[i] );
        std::cout << "*"
                  << ( e.second.isElement()
                       ? NC::AtomUtils::elementZToName( e.second.Z() )
                       : "Z" + std::to_string( e.second.Z() ) + "A"
                       + std::to_string( e.second.A() ) );
      }
    }
    std::cout << std::endl;
  }

  //Formatting of formulas:
  using NCs = NC::AtomUtils::NamedCounts;
  for ( const NCs& cf : {
      NCs{ {"Al",2}, {"O",3} }, NCs{ {"O",3}, {"Al",2} },
      NCs{ {"Al",4}, {"O",6} }, NCs{ {"Al",0.5}, {"O",1.5} },
      NCs{ {"Al",0.9}, {"Cr",0.1} }, NCs{ {"Al",1./3}, {"Cr",2./3} },
      NCs{ {"Al",0.99}, {"Cr",0.005}, {"B10",0.005} },
      NCs{ {"Al",0.3333}, {"Cr",0.6667} },
      NCs{ {"Si",1./97}, {"O",1} }, NCs{ {"Si",1./97}, {"O",1./89} },
      NCs{ {"O",1}, {"H",2}, {"C",1}, {"Cl",1} },
      NCs{ {"Zn",1}, {"H",2}, {"B",1} },
      NCs{ {"O",1}, {"H2",2} }, NCs{ {"O",1}, {"D",1}, {"H2",1} },
      NCs{ {"C",2}, {"H3",1}, {"H1",1}, {"H",1}, {"B",1} },
      NCs{ {"Al",1}, {"Al",2} }, NCs{ {"O16",1}, {"Al",1} },
      NCs{ {"B10",3} }, NCs{ {"Al",3} }, NCs{ {"Al",1e15}, {"O",1} },
      NCs{ {"Al",1e6}, {"O",3e6} }, NCs{ {"Al",1.23456789}, {"O",2} },
      NCs{} } ) {
    std::cout << "formatChemicalFormula(";
    for ( auto& e : cf )
      std::cout << ( &e == &cf.front() ? "" : "," ) << e.first << ':'
                << NC::fmt( e.second );
    std::cout << ") = \"" << NC::AtomUtils::formatChemicalFormula( cf ) << '"'
              << std::endl;
  }

}
