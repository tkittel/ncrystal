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
  using R = NCV::PhononOrderScaling::Range;
  bool isBadInput( std::vector<R> v )
  {
    bool bad = false;
    try {
      NCV::PhononOrderScaling s( std::move( v ) );
    } catch ( NC::Error::BadInput& e ) {
      std::cout << "BadInput: " << e.what() << "\n";
      bad = true;
    }
    return bad;
  }
}

int main()
{
  NCV::PhononOrderScaling triv;
  REQUIRE( triv.isTrivial() && triv.factor( 1 ) == 1.0 );
  REQUIRE( triv.toString().empty() );

  //Ranges with factor 1 are dropped, the rest sorted:
  NCV::PhononOrderScaling s( { R{ 7, NC::NullOpt, 0.0 }, R{ 6, 6, 1.0 },
                               R{ 2, 5, 0.5 } } );
  REQUIRE( s.ranges().size() == 2 );
  std::cout << "scaling: " << s.toString() << "\n";
  for ( unsigned n = 1; n <= 9; ++n )
    std::cout << "  factor(" << n << ") = " << NC::fmt( s.factor( n ) ) << "\n";
  REQUIRE( s.factor( 1 ) == 1.0 && s.factor( 2 ) == 0.5 && s.factor( 5 ) == 0.5 );
  REQUIRE( s.factor( 6 ) == 1.0 && s.factor( 7 ) == 0.0 );
  REQUIRE( s.factor( 4000000000u ) == 0.0 );

  NCV::PhononOrderScaling s2( { R{ 2, 5, 0.5 }, R{ 7, NC::NullOpt, 0.0 } } );
  REQUIRE( s == s2 && !( s < s2 ) && !( s2 < s ) );
  NCV::PhononOrderScaling s3( { R{ 2, 5, 0.5 }, R{ 7, 9, 0.0 } } );
  REQUIRE( s != s3 && ( s < s3 ) != ( s3 < s ) );
  REQUIRE( triv < s && !( s < triv ) );
  REQUIRE( NCV::PhononOrderScaling( { R{ 1, 2, 1.0 } } ) == triv );

  REQUIRE( isBadInput( { R{ 0, 2, 0.5 } } ) );
  REQUIRE( isBadInput( { R{ 3, 2, 0.5 } } ) );
  REQUIRE( isBadInput( { R{ 1, 2, -0.5 } } ) );
  REQUIRE( isBadInput( { R{ 1, 2, NC::kInfinity } } ) );
  REQUIRE( isBadInput( { R{ 1, 3, 0.5 }, R{ 3, NC::NullOpt, 0.0 } } ) );
  REQUIRE( isBadInput( { R{ 5, NC::NullOpt, 0.5 }, R{ 7, 8, 0.0 } } ) );
  REQUIRE( isBadInput( { R{ 2, 5, 0.5 }, R{ 3, 4, 1.0 } } ) );
  REQUIRE( !isBadInput( { R{ 1, 3, 0.5 }, R{ 4, NC::NullOpt, 0.0 } } ) );
  std::cout << "All OK\n";
  return 0;
}
