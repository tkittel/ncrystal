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
#include "NCrystal/internal/vdos/NCVDOSToScatKnl.hh"
#include <iostream>

namespace NC = NCrystal;
namespace NCV = NCrystal::VDOS;
#define REQUIRE(x) nc_assert_always(x)

namespace {
  using S = NCV::PhononOrderScaling;
  bool isBadInput( const char * str )
  {
    bool bad = false;
    try {
      S s( str );
    } catch ( NC::Error::BadInput& e ) {
      std::cout << "BadInput: " << e.what() << "\n";
      bad = true;
    }
    return bad;
  }
  double factor( const S& s, unsigned n )
  {
    for ( auto& r : s.createRanges() )
      if ( n >= r.low && ( !r.high.has_value() || n <= r.high.value() ) )
        return r.factor;
    return 1.0;
  }
  void show( const char * str )
  {
    std::cout << '"' << str << "\" -> \"" << S( str ).toString() << "\"\n";
  }
}

int main()
{
  S triv;
  REQUIRE( triv.isTrivial() && triv.toString().empty() );
  REQUIRE( triv.createRanges().empty() );
  REQUIRE( S( "" ) == triv && S( " ; " ) == triv );

  //Sorted, with ranges of factor 1 dropped:
  S s( "7-:0;6-6:1;2-5:0.5" );
  REQUIRE( s.createRanges().size() == 2 );
  std::cout << "scaling: " << s.toString() << "\n";
  for ( unsigned n = 1; n <= 9; ++n )
    std::cout << "  factor(" << n << ") = " << NC::fmt( factor( s, n ) ) << "\n";
  REQUIRE( factor( s, 1 ) == 1.0 && factor( s, 2 ) == 0.5 );
  REQUIRE( factor( s, 5 ) == 0.5 && factor( s, 6 ) == 1.0 );
  REQUIRE( factor( s, 7 ) == 0.0 && factor( s, 4000000000u ) == 0.0 );

  //Normalised, so equal scalings compare equal:
  show( " 4-: 0 ; 2-3 :-0 " );
  show( "2-3:0.25;4-6:0.25;8-9:0.25" );
  show( "1-2:1" );
  show( "3-3:0.1000000000000000055511151231257827" );
  REQUIRE( S( "2-5:0.5;7-:0" ) == s && !( s < S( "2-5:0.5;7-:0" ) ) );
  REQUIRE( S( "2-3:0;4-:0" ) == S( "2-:0" ) );
  REQUIRE( S( "2-5:0.5;7-9:0" ) != s );
  REQUIRE( ( s < S( "2-5:0.5;7-9:0" ) ) != ( S( "2-5:0.5;7-9:0" ) < s ) );
  REQUIRE( triv < s && !( s < triv ) );

  //The string round-trips:
  S s4( "2-:0.1;1-1:0.30000000000000004" );
  REQUIRE( S( s4.toString() ) == s4 );
  REQUIRE( s4.createRanges().at(0).factor == 0.30000000000000004 );

  REQUIRE( isBadInput( "0-2:0.5" ) );
  REQUIRE( isBadInput( "3-2:0.5" ) );
  REQUIRE( isBadInput( "1-2:-0.5" ) );
  REQUIRE( isBadInput( "1-2:inf" ) );
  REQUIRE( isBadInput( "1-3:0.5;3-:0" ) );
  REQUIRE( isBadInput( "5-:0.5;7-8:0" ) );
  REQUIRE( isBadInput( "2-5:0.5;3-4:1" ) );
  REQUIRE( isBadInput( "2:0.5" ) );
  REQUIRE( isBadInput( "2-5" ) );
  REQUIRE( isBadInput( "a-5:1" ) );
  REQUIRE( isBadInput( "2-5:x" ) );
  REQUIRE( !isBadInput( "1-3:0.5;4-:0" ) );
  std::cout << "All OK\n";
  return 0;
}
