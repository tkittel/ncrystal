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

//Tests of linkedGroups (NCLinkedGroups.hh): explicit cases, and for random
//items that all pairs in a group are linked and that the partition does not
//depend on the order of the items.

#include "NCrystal/internal/utils/NCLinkedGroups.hh"
#include "NCrystal/internal/utils/NCRandUtils.hh"
#include <iostream>
#include <algorithm>

namespace NC = NCrystal;
#define REQUIRE(x) nc_assert_always(x)

namespace {

  //Groups of items with one variable (scales 1):
  std::vector<std::size_t> groups1( const std::vector<std::size_t>& cls,
                                    const NC::VectD& v, double tol )
  {
    const NC::VectD scales( v.size(), 1.0 );
    const NC::LinkVariable var{ v, scales, tol };
    return NC::linkedGroups( cls, NC::Span<const NC::LinkVariable>( &var,
                                                                    &var + 1 ) );
  }

  void show( const char * descr, const std::vector<std::size_t>& g )
  {
    std::cout << descr << ':';
    for ( auto e : g )
      std::cout << ' ' << e;
    std::cout << std::endl;
  }

  //Canonical form of a partition (group of each item, numbered by smallest
  //item):
  std::vector<std::size_t> canonical( const std::vector<std::size_t>& g )
  {
    std::vector<std::size_t> res( g.size() );
    std::vector<std::size_t> map( g.size() + 1, g.size() );
    std::size_t next = 0;
    for ( auto i : NC::ncrange( g.size() ) ) {
      if ( map.at( g[i] ) == g.size() )
        map.at( g[i] ) = next++;
      res[i] = map.at( g[i] );
    }
    return res;
  }

  void testRandom()
  {
    NC::RandXRSRImpl rng( 1234 );
    unsigned ncases = 0;
    for ( int icase = 0; icase < 200; ++icase ) {
      const std::size_t n = 1 + static_cast<std::size_t>( rng.generate()
                                                           * 40 );
      std::vector<std::size_t> cls( n );
      NC::VectD v1( n ), s1( n ), v2( n ), s2( n );
      for ( auto i : NC::ncrange( n ) ) {
        cls[i] = static_cast<std::size_t>( rng.generate() * 3 );
        v1[i] = std::floor( rng.generate() * 20 ) * 0.01;
        s1[i] = 1.0 + rng.generate();
        v2[i] = rng.generate();
        s2[i] = 1.0;
      }
      const NC::LinkVariable vars[2] = { { v1, s1, 0.012 }, { v2, s2, 0.3 } };
      const auto g = NC::linkedGroups( cls, vars );
      REQUIRE( g.size() == n );
      //All pairs in a group are linked:
      for ( auto i : NC::ncrange( n ) )
        for ( auto j : NC::ncrange( n ) ) {
          if ( g[i] != g[j] )
            continue;
          REQUIRE( cls[i] == cls[j] );
          REQUIRE( NC::ncabs( v1[i] - v1[j] )
                   <= 0.012 * NC::ncmax( s1[i], s1[j] ) );
          REQUIRE( NC::ncabs( v2[i] - v2[j] ) <= 0.3 );
        }
      //Same partition for the items in reverse order:
      std::vector<std::size_t> rcls( cls.rbegin(), cls.rend() );
      NC::VectD rv1( v1.rbegin(), v1.rend() ), rs1( s1.rbegin(), s1.rend() );
      NC::VectD rv2( v2.rbegin(), v2.rend() ), rs2( s2.rbegin(), s2.rend() );
      const NC::LinkVariable rvars[2] = { { rv1, rs1, 0.012 },
                                          { rv2, rs2, 0.3 } };
      const auto rg = NC::linkedGroups( rcls, rvars );
      std::vector<std::size_t> back( rg.rbegin(), rg.rend() );
      REQUIRE( canonical( back ) == canonical( g ) );
      ++ncases;
    }
    std::cout << "Random cases: linked groups, independent of order, in "
              << ncases << " cases" << std::endl;
  }
}

int main()
{
  show( "chain 0,0.1,0.2 (tol 0.1)", groups1( { 0, 0, 0 },
                                              { 0.0, 0.1, 0.2 }, 0.1 ) );
  show( "two clusters", groups1( { 0, 0, 0, 0 },
                                 { 0.0, 1.0, 0.05, 1.02 }, 0.1 ) );
  show( "classes differ", groups1( { 0, 1, 0 }, { 0.0, 0.0, 0.0 }, 0.1 ) );
  show( "single item", groups1( { 0 }, { 5.0 }, 0.1 ) );
  testRandom();
  return 0;
}
