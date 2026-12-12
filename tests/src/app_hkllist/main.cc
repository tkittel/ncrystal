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


// Tests of the HKLList class (families and their explicit members).

#include "NCrystal/interfaces/NCInfoTypes.hh"
#include "NCrystal/internal/utils/NCVector.hh"
#include "NCrystal/internal/utils/NCRandUtils.hh"
#include <iostream>

namespace NC = NCrystal;

#define REQUIRE(x) nc_assert_always(x)

namespace {
  NC::HKLInfo fam( unsigned mult, double d, int h )
  {
    NC::HKLInfo hi;
    hi.hkl = NC::HKL( h, 0, 0 );
    hi.multiplicity = mult;
    hi.dspacing = d;
    hi.fsquared = 1.0;
    return hi;
  }

  void dump( const NC::HKLList& l )
  {
    std::cout << "  type=" << l.type() << " size=" << l.size() << '\n';
    for ( auto i : NC::ncrange( l.size() ) ) {
      std::cout << "    d=" << l[i].dspacing << " mult="
                << l[i].multiplicity << " hkl=" << l[i].hkl.h;
      const unsigned nm = l[i].multiplicity / 2;
      if ( l.type() == NC::HKLInfoType::ExplicitHKLs ) {
        std::cout << " members:";
        for ( auto j : NC::ncrange( nm ) ) {
          const auto& m = l.explicitHKL( i, j );
          std::cout << " (" << m.h << "," << m.k << "," << m.l << ")";
        }
      } else if ( l.type() == NC::HKLInfoType::ExplicitNormals ) {
        std::cout << " normals:";
        for ( auto j : NC::ncrange( nm ) ) {
          const auto& n = l.explicitNormal( i, j );
          std::cout << " (" << n[0] << "," << n[1] << "," << n[2] << ")";
        }
      }
      std::cout << '\n';
    }
  }

  template<class TFct>
  void requireLogicError( TFct f )
  {
    bool caught = false;
    try {
      f();
    } catch ( NC::Error::LogicError& ) {
      caught = true;
    }
    REQUIRE( caught );
  }

  bool dDescending( const NC::HKLInfo& a, const NC::HKLInfo& b )
  {
    //Families with equal d are only identical if their hkl is:
    if ( a.dspacing != b.dspacing )
      return a.dspacing > b.dspacing;
    return a.hkl < b.hkl;
  }

  void testRandomSorts()
  {
    //Sorting random lists (with many equal d-spacings) must give the same as
    //std::stable_sort of (family, members) entries:
    NC::RandXRSRImpl rng( 123 );
    for ( int itest = 0; itest < 200; ++itest ) {
      const bool explicitHKLs = itest % 2;
      const std::size_t n = rng.genUInt64() % 300;
      NC::HKLList l( explicitHKLs ? NC::HKLInfoType::ExplicitHKLs
                                  : NC::HKLInfoType::SymEqvGroup );
      using Entry = std::pair<NC::HKLInfo,std::vector<NC::HKL>>;
      std::vector<Entry> ref;
      for ( auto i : NC::ncrange( n ) ) {
        const unsigned nm = 1 + static_cast<unsigned>( rng.genUInt64() % 5 );
        NC::HKLInfo hi = fam( 2 * nm,
                              static_cast<double>( rng.genUInt64() % 7 ),
                              static_cast<int>( i ) );
        std::vector<NC::HKL> m;
        for ( auto j : NC::ncrange( nm ) )
          m.emplace_back( static_cast<int>( i ), static_cast<int>( j ), 0 );
        if ( explicitHKLs )
          l.push_back( hi, m.data() );
        else
          l.push_back( hi );
        ref.emplace_back( hi, m );
      }
      l.sortFamilies( dDescending );
      std::stable_sort( ref.begin(), ref.end(),
                        []( const Entry& a, const Entry& b )
                        { return dDescending( a.first, b.first ); } );
      REQUIRE( l.size() == ref.size() );
      std::size_t i = 0;
      for ( auto& e : l ) {
        REQUIRE( e.hkl == ref[i].first.hkl );
        REQUIRE( e.dspacing == ref[i].first.dspacing );
        REQUIRE( e.multiplicity == ref[i].first.multiplicity );
        if ( explicitHKLs )
          for ( auto j : NC::ncrange( e.multiplicity / 2 ) )
            REQUIRE( l.explicitHKL( i, j ) == ref[i].second.at( j ) );
        ++i;
      }
    }
    std::cout << "Random sorts OK\n";
  }

  void testLargeList()
  {
    //Lists spanning several storage blocks, also when growing again after
    //shrink_to_fit, and after moves:
    const NC::HKL m3[] = { NC::HKL(1,0,0), NC::HKL(0,1,0), NC::HKL(0,0,1) };
    auto check = []( const NC::HKLList& l, std::size_t n )
    {
      REQUIRE( l.size() == n );
      for ( auto i : NC::ncrange( n ) ) {
        //Sorted by descending d, which is set to the original index here:
        REQUIRE( l[i].dspacing == static_cast<double>( n - 1 - i ) );
        REQUIRE( l[i].hkl.h == static_cast<int>( n - 1 - i ) );
        REQUIRE( l.explicitHKL( i, 0 ).h == l[i].hkl.h );
        REQUIRE( l.explicitHKL( i, 2 ) == NC::HKL(0,0,1) );
      }
    };
    NC::HKLList l( NC::HKLInfoType::ExplicitHKLs );
    auto add = [&l,&m3]( std::size_t i )
    {
      NC::HKL m[3] = { m3[0], m3[1], m3[2] };
      m[0].h = static_cast<int>( i );
      l.push_back( fam( 6, static_cast<double>( i ), static_cast<int>( i ) ),
                   m );
    };
    for ( auto i : NC::ncrange( 20000 ) )
      add( i );
    l.sortFamilies( dDescending );
    check( l, 20000 );
    l.shrink_to_fit();
    check( l, 20000 );
    for ( auto i : NC::ncrange( 20000, 30000 ) )
      add( i );
    l.sortFamilies( dDescending );
    l.shrink_to_fit();
    NC::HKLList l2( std::move( l ) );
    check( l2, 30000 );
    l = std::move( l2 );
    check( l, 30000 );
    //Erase every third family (including members, which are compacted):
    l.eraseFamiliesIf( []( const NC::HKLInfo& hi )
                       { return hi.hkl.h % 3 == 0; } );
    l.shrink_to_fit();
    REQUIRE( l.size() == 20000 );
    for ( auto i : NC::ncrange( l.size() ) ) {
      REQUIRE( l[i].hkl.h % 3 != 0 );
      REQUIRE( l.explicitHKL( i, 0 ).h == l[i].hkl.h );
      REQUIRE( l.explicitHKL( i, 2 ) == NC::HKL(0,0,1) );
      if ( i )
        REQUIRE( l[i].dspacing < l[i-1].dspacing );
    }
    add( 99999 );
    REQUIRE( l.back().hkl.h == 99999 && l.explicitHKL( 20000, 0 ).h == 99999 );
    l.eraseFamiliesIf( []( const NC::HKLInfo& ) { return true; } );
    REQUIRE( l.empty() );
    std::cout << "Large list OK\n";
  }

  void testErase()
  {
    //Members not in family order (after sorting) stay in place:
    NC::HKLList l( NC::HKLInfoType::ExplicitHKLs );
    const NC::HKL a[] = { NC::HKL(1,0,0) };
    const NC::HKL b[] = { NC::HKL(2,0,0), NC::HKL(0,2,0) };
    const NC::HKL c[] = { NC::HKL(3,0,0) };
    l.push_back( fam( 2, 1.0, 1 ), a );
    l.push_back( fam( 4, 2.0, 2 ), b );
    l.push_back( fam( 2, 3.0, 3 ), c );
    l.sortFamilies( dDescending );
    l.eraseFamiliesIf( []( const NC::HKLInfo& hi ) { return hi.hkl.h == 2; } );
    REQUIRE( l.size() == 2 );
    REQUIRE( l.explicitHKL( 0, 0 ) == NC::HKL(3,0,0) );
    REQUIRE( l.explicitHKL( 1, 0 ) == NC::HKL(1,0,0) );
    //Lists without members:
    NC::HKLList l2;
    for ( auto i : NC::ncrange( 10 ) )
      l2.push_back( fam( 2, 1.0 + i, static_cast<int>( i ) ) );
    l2.eraseFamiliesIf( []( const NC::HKLInfo& hi ) { return hi.hkl.h < 5; } );
    REQUIRE( l2.size() == 5 && l2.front().hkl.h == 5 );
    std::cout << "Erase OK\n";
  }
}

int main()
{
  testRandomSorts();
  testLargeList();
  testErase();

  std::cout << "Default (SymEqvGroup) list:\n";
  {
    NC::HKLList l;
    REQUIRE( l.type() == NC::HKLInfoType::SymEqvGroup );
    REQUIRE( l.empty() );
    l.push_back( fam( 2, 1.0, 1 ) );
    l.push_back( fam( 4, 3.0, 2 ) );
    l.push_back( fam( 6, 2.0, 3 ) );
    const NC::HKL hkl( 1, 0, 0 );
    requireLogicError( [&l,&hkl](){ l.push_back( fam( 2, 1.0, 1 ), &hkl ); } );
    l.sortFamilies( dDescending );
    l.shrink_to_fit();
    dump( l );
    REQUIRE( l.front().dspacing == 3.0 && l.back().dspacing == 1.0 );
    REQUIRE( std::next( l.begin(), 2 )->dspacing == 1.0 );
    REQUIRE( l.end() - l.begin() == 3 );
    l.clear();
    REQUIRE( l.empty() && l.type() == NC::HKLInfoType::SymEqvGroup );
  }

  std::cout << "ExplicitHKLs list:\n";
  {
    NC::HKLList l( NC::HKLInfoType::ExplicitHKLs );
    requireLogicError( [&l](){ l.push_back( fam( 2, 1.0, 1 ) ); } );
    const NC::HKL a[] = { NC::HKL(1,0,0) };
    const NC::HKL b[] = { NC::HKL(2,0,0), NC::HKL(0,2,0), NC::HKL(0,0,2) };
    const NC::HKL c[] = { NC::HKL(3,0,0), NC::HKL(0,3,0) };
    l.push_back( fam( 2, 1.0, 1 ), a );
    l.push_back( fam( 6, 3.0, 2 ), b );
    l.push_back( fam( 4, 1.0, 3 ), c );//same d as first
    REQUIRE( l.explicitHKL( 1, 2 ) == NC::HKL(0,0,2) );
    l.sortFamilies( dDescending );
    l.shrink_to_fit();
    dump( l );
    //(HKL::operator< sorts (3,0,0) before (1,0,0)):
    REQUIRE( l[0].hkl.h == 2 && l[1].hkl.h == 3 && l[2].hkl.h == 1 );
    for ( auto i : NC::ncrange( l.size() ) )
      REQUIRE( l.explicitHKL( i, 0 ).h == l[i].hkl.h );
    //Moved lists keep their content:
    NC::HKLList l2 = std::move( l );
    REQUIRE( l2.size() == 3 && l2.explicitHKL( 0, 2 ) == NC::HKL(0,0,2) );
    l2.clear();
    REQUIRE( l2.empty() && l2.type() == NC::HKLInfoType::ExplicitHKLs );
    l2.push_back( fam( 2, 5.0, 7 ), a );
    REQUIRE( l2.explicitHKL( 0, 0 ) == NC::HKL(1,0,0) );
  }

  std::cout << "ExplicitNormals list:\n";
  {
    NC::HKLList l( NC::HKLInfoType::ExplicitNormals );
    const NC::HKL hkl( 1, 0, 0 );
    requireLogicError( [&l,&hkl](){ l.push_back( fam( 2, 1.0, 1 ), &hkl ); } );
    const NC::HKLInfo::Normal n1[] = { NC::HKLInfo::Normal{ 1.0, 0.0, 0.0 } };
    const NC::HKLInfo::Normal n2[] = { NC::HKLInfo::Normal{ 0.0, 1.0, 0.0 },
                                       NC::HKLInfo::Normal{ 0.0, 0.0, 1.0 } };
    l.push_back( fam( 2, 1.0, 1 ), n1 );
    l.push_back( fam( 4, 2.0, 2 ), n2 );
    l.sortFamilies( dDescending );
    dump( l );
    REQUIRE( l.explicitNormal( 0, 1 ).as<NC::Vector>().z() == 1.0 );
    REQUIRE( l.explicitNormal( 1, 0 ).as<NC::Vector>().x() == 1.0 );
  }
  return 0;
}
