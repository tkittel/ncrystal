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

#include "NCrystal/internal/cif/NCNCMATUtils.hh"
#include <iostream>

//Tests of the helpers for writing NCMAT text (NCNCMATUtils.hh).

namespace NC = NCrystal;
namespace NCU = NCrystal::NCMATUtils;
#define REQUIRE(x) nc_assert_always(x)

namespace {

  void testParse( const char * text )
  {
    std::cout << "parse \"" << text << "\": ";
    try {
      auto r = NCU::parseAtomComposition( text );
      if ( r.name.has_value() )
        std::cout << "name=" << r.name.value() << " ";
      REQUIRE( r.composition.names.size() == r.composition.fractions.size() );
      for ( auto i : NC::ncrange( r.composition.names.size() ) )
        std::cout << ( i ? " " : "" )
                  << NC::fmt( r.composition.fractions[i] ) << " "
                  << r.composition.names[i];
      std::cout << std::endl;
    } catch ( NC::Error::BadInput& e ) {
      std::cout << "BadInput: " << e.what() << std::endl;
    }
  }

  void testLabels( std::vector<const char*> texts )
  {
    std::vector<NC::AtomUtils::AtomComposition> roles;
    std::cout << "labels";
    for ( auto t : texts ) {
      std::cout << " [" << t << "]";
      auto c = NCU::parseAtomComposition( t );
      roles.push_back( std::move( c.composition ) );
    }
    auto r = NCU::assignLabels( roles );
    REQUIRE( r.labels.size() == roles.size() );
    std::cout << ":";
    for ( auto& l : r.labels )
      std::cout << " " << l;
    for ( auto& l : r.atomdbLines )
      std::cout << " | " << l;
    std::cout << std::endl;
  }

  void testFractions( std::vector<std::uint64_t> counts,
                      std::vector<double> occus,
                      double rtol = NCU::defaultScalarRTol )
  {
    std::cout << "fractions";
    for ( auto i : NC::ncrange( counts.size() ) )
      std::cout << " " << counts[i] << "x" << NC::fmt( occus[i] );
    std::cout << ":";
    try {
      auto r = NCU::elementFractions( counts, occus, rtol );
      REQUIRE( r.size() == counts.size() );
      for ( auto& e : r )
        std::cout << " [" << e.occupancyText << "|" << e.fractionText
                  << "|" << NC::fmt( e.fraction ) << "]";
      std::cout << std::endl;
    } catch ( NC::Error::BadInput& e ) {
      std::cout << " BadInput: " << e.what() << std::endl;
    }
  }
}

int main()
{
  //Valid compositions (incl. normalisations, merging and sorting):
  for ( auto t : { "Al", "  Al  ", "0.2 Al 0.8 Cr", "X is 0.2 Al 0.8 Cr",
                   "Foo is Al", "1 Al", "0.5 Cu 0.5 Al", "0.5 H2 0.5 D",
                   "H2", "H3", "T", "U238",
                   "0.25 Al .25 Cr 0.5 Al", "0.3 Cr 0.7 Al 1e-6 Fe",
                   "0.333333 Al 0.333333 Cr 0.333333 Fe", "+0.5 Al 5e-1 B10" } )
    testParse( t );

  //Invalid compositions:
  for ( auto t : { "", "  ", "X is", "is Al", "X is Al Cr", "0.5 Al",
                   "Al0", "Al000", "Al013",
                   "0.5 Al 0.5", "Al5", "Al301", "Al1000", "Al_",
                   "X", "X1", "D2", "Xx", "al", "0_5 Al 0.5 Cr",
                   "0,5 Al 0,5 Cr", "0 Al 1 Cr", "1.5 Al -0.5 Cr",
                   "0.5 Al 0.4 Cr", "nan Al", "inf Al", "1/2 Al 1/2 Cr",
                   "0.5 Al\xd9\xa1 0.5 Cr" } )
    testParse( t );

  //Normalisation of compositions directly:
  {
    using VPDS = std::vector<std::pair<double,std::string>>;
    for ( auto& v : { VPDS{ { 0.4, "Fe" }, { 0.6, "Fe" } },
                      VPDS{ { 0.5, "H2" }, { 0.5, "D" } },
                      VPDS{ { 0.25, "Cr" }, { 0.75, "Al" } },
                      VPDS{ { 0.5, "Al5" }, { 0.5, "Al" } },
                      VPDS{ { 0.5, "Al013" }, { 0.5, "Al" } },
                      VPDS{ { 1.0, "Al0" } },
                      VPDS{ { 0.5, "Al" }, { 0.4, "Cr" } },
                      VPDS{ { 1.5, "Al" } },
                      VPDS{} } ) {
      std::cout << "normalise";
      NC::AtomUtils::AtomComposition c;
      for ( auto& e : v ) {
        std::cout << " (" << NC::fmt( e.first ) << "," << e.second << ")";
        c.fractions.push_back( e.first );
        c.names.push_back( e.second );
      }
      std::cout << ":";
      try {
        auto r = NC::AtomUtils::normaliseAtomComposition( c );
        for ( auto i : NC::ncrange( r.names.size() ) )
          std::cout << " " << NC::fmt( r.fractions[i] ) << " " << r.names[i];
        std::cout << std::endl;
      } catch ( NC::Error::BadInput& e ) {
        std::cout << " BadInput: " << e.what() << std::endl;
      }
    }
  }

  //Pretty names:
  for ( auto n : { "Al", "B10", "H", "H1", "H2", "H3", "D", "T", "U238",
                   "X", "X1", "X99", "X9999", "Al5", "foo" } )
    std::cout << "prettyName " << n << ": "
              << NC::AtomUtils::AtomSymbol( n ).prettyName() << std::endl;

  //Labels:
  testLabels( { "Al" } );
  testLabels( { "Al", "O" } );
  testLabels( { "Al", "O", "Al" } );
  testLabels( { "0.2 Al 0.8 Cr", "Al" } );
  testLabels( { "0.5 Al 0.5 Cr", "0.5 Al 0.5 Cr", "B10" } );
  testLabels( { "0.333333333333333333 Al 0.666666666666666667 Cr" } );
  testLabels( { "D", "H2", "H" } );
  {
    //10000 roles (X1..X9999 and X), but not more:
    std::vector<NC::AtomUtils::AtomComposition> roles;
    for ( auto i : NC::ncrange( 10001 ) ) {
      (void)i;
      roles.push_back( std::move( NCU::parseAtomComposition( "Al" )
                                  .composition ) );
    }
    NC::Span<const NC::AtomUtils::AtomComposition> sp( roles );
    auto r = NCU::assignLabels( sp.subspan( 0, 10000 ) );
    REQUIRE( r.labels.size() == 10000 );
    std::cout << "10000 labels: " << r.labels.front() << " " << r.labels[1]
              << " ... " << r.labels[9998] << " " << r.labels.back()
              << " | " << r.atomdbLines.back() << std::endl;
    try {
      NCU::assignLabels( sp );
      REQUIRE( false );
    } catch ( NC::Error::BadInput& e ) {
      std::cout << "10001 labels: BadInput: " << e.what() << std::endl;
    }
  }

  //Fractions:
  testFractions( { 1 }, { 1.0 } );
  testFractions( { 2, 1 }, { 1.0, 1.0 } );
  testFractions( { 4, 8, 12 }, { 1.0, 1.0, 1.0 } );
  testFractions( { 1, 1 }, { 0.9, 1.0 } );
  testFractions( { 2, 3 }, { 0.5, 1.0 / 3.0 } );
  testFractions( { 2, 3 }, { 0.5, 1.0 / 3.0 + 1e-15 } );
  testFractions( { 1, 1 }, { 0.123, 1.0 } );
  testFractions( { 1, 1 }, { 0.1234567891, 1.0 }, 1e-6 );
  testFractions( { 1, 2, 3 }, { 0.7, 0.123, 1.0 } );
  //Largest denominator of exact fractions (1000):
  testFractions( { 15, 985 }, { 1.0, 1.0 } );
  testFractions( { 1, 999 }, { 1.0, 1.0 } );
  testFractions( { 1, 1000 }, { 1.0, 1.0 } );
  testFractions( { 1, 1 }, { 1.0 / 37.0, 1.0 / 27.0 } );
  //Overflow of the exact fractions (falls back to numbers):
  const std::uint64_t two62 = std::uint64_t(1) << 62;
  testFractions( { 1, two62 }, { 1.0, 1.0 } );//(no overflow)
  testFractions( { two62, two62 }, { 1.0, 1.0 } );//(no overflow)
  testFractions( { two62, two62, two62, two62 }, { 1.0, 1.0, 1.0, 1.0 } );
  testFractions( { 3, two62 }, { 1.0/7.0, 1.0 } );
  testFractions( { 1, 1, 1 }, { 1.0/37.0, 1.0/38.0, 1.0/39.0 } );
  //Invalid:
  testFractions( { 1, 1 }, { 0.0, 1.0 } );
  testFractions( { 1, 1 }, { 1.5, 1.0 } );
  testFractions( { 0, 1 }, { 1.0, 1.0 } );
  testFractions( {}, {} );
  return 0;
}
