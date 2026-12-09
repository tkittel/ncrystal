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

#include "NCrystal/internal/phys_utils/NCUijUtils.hh"
#include "NCrystal/internal/utils/NCRandUtils.hh"
#include "NCrystal/internal/utils/NCMath.hh"
#include <iostream>
#include <set>

//Tests of the UijUtils functions for anisotropic displacement tensors.

namespace NC = NCrystal;
namespace U = NC::UijUtils;
#define REQUIRE(x) nc_assert_always(x)

namespace {

  //(values below 1e-15 printed as 0, for platform-independent output):
  std::string str( const U::Uij& u )
  {
    std::ostringstream ss;
    ss << '(';
    for ( auto i : NC::ncrange( 6 ) )
      ss << ( i ? ", " : "" )
         << NC::fmt( NC::ncabs( u[i] ) < 1e-15 ? 0.0 : u[i], "%.10g" );
    ss << ')';
    return ss.str();
  }

  bool uijeq( const U::Uij& a, const U::Uij& b, double tol = 1e-12 )
  {
    for ( auto i : NC::ncrange( 6 ) )
      if ( !NC::floateq( a[i], b[i], tol, tol ) )
        return false;
    return true;
  }

  const NC::SGSymmetry& sgsym( const char * s )
  {
    return NC::SGSymmetry::get( NC::SpaceGroup( s,
                                                NC::SpaceGroupParseMode::Strict ) );
  }

  //Run f, which must throw BadInput, and print the message:
  template<class TFct>
  void expectBadInput( TFct f )
  {
    try {
      f();
    } catch ( NC::Error::BadInput& e ) {
      std::cout << "  BadInput: " << e.what() << std::endl;
      return;
    }
    NCRYSTAL_THROW(LogicError,"Expected BadInput exception not thrown");
  }

  void testConversions()
  {
    std::cout << "Conversions:" << std::endl;
    const U::Uij u{ 0.012, 0.009, 0.015, 0.002, 0.003, 0.001 };
    //In a cubic cell, Ustar = Ustd/a^2 and Ueq = trace/3:
    const auto mc = U::cellMetric( 4.0, 4.0, 4.0, 90.0, 90.0, 90.0 );
    const auto us = U::convertUstdToUstar( u, mc );
    for ( auto i : NC::ncrange( 6 ) )
      REQUIRE( NC::floateq( us[i], u[i] / 16.0, 1e-14, 0.0 ) );
    REQUIRE( NC::floateq( U::calcUeqFromUstar( us, mc ), 0.012, 1e-14, 0.0 ) );
    //Round trips in a triclinic cell:
    const auto mt = U::cellMetric( 5.0, 6.0, 7.0, 80.0, 95.0, 100.0 );
    const auto ust = U::convertUstdToUstar( u, mt );
    REQUIRE( uijeq( U::convertUstarToUstd( ust, mt ), u ) );
    REQUIRE( uijeq( U::convertUstdToUstar( U::convertUstarToUstd( ust, mt ),
                                           mt ), ust ) );
    std::cout << "  Ueq (triclinic): "
              << NC::fmt( U::calcUeqFromUstar( ust, mt ), "%.10g" ) << std::endl;
    //Ueq is the mean of the eigenvalues of Ucart:
    const auto ev = U::calcUcartEigenvalues( ust, mt );
    REQUIRE( ev[0] <= ev[1] && ev[1] <= ev[2] && ev[0] > 0.0 );
    REQUIRE( NC::floateq( ( ev[0] + ev[1] + ev[2] ) / 3.0,
                          U::calcUeqFromUstar( ust, mt ), 1e-12, 0.0 ) );
    //Ueq with uncertainties: none without them. In an orthogonal cell only
    //the diagonal components contribute, each with weight 1/3 (in
    //quadrature):
    const NC::CellParameters cc{ 4.0, 4.0, 4.0, 90.0, 90.0, 90.0 };
    const NC::CellParameters noerr{ 0.0, 0.0, 0.0, 0.0, 0.0, 0.0 };
    const U::Uij uerr{ 3e-4, 3e-4, 6e-4, 1e-4, 1e-4, 1e-4 };
    auto r0 = U::calcUeqWithUncertainty( u, cc, U::Uij{}, noerr );
    REQUIRE( r0.first == U::calcUeqFromUstar( us, mc ) && r0.second == 0.0 );
    auto r1 = U::calcUeqWithUncertainty( u, cc, uerr, noerr );
    REQUIRE( r1.first == r0.first );
    REQUIRE( NC::floateq( r1.second, std::sqrt( 2.0 * 1e-8 + 4e-8 ),
                          1e-12, 0.0 ) );
    //(lengths do not matter for Ueq of Ustd, angles do):
    auto r2 = U::calcUeqWithUncertainty( u, cc, U::Uij{},
                                           { 0.1, 0.1, 0.1, 0.0, 0.0, 0.0 } );
    REQUIRE( r2.second < 1e-15 );
    const NC::CellParameters ct{ 5.0, 6.0, 7.0, 80.0, 95.0, 100.0 };
    auto r3 = U::calcUeqWithUncertainty( u, ct, uerr,
                                           { 0.0, 0.0, 0.0, 0.1, 0.1, 0.1 } );
    REQUIRE( r3.first == U::calcUeqFromUstar( ust, mt ) );
    std::cout << "  Ueq with uncertainty (triclinic): "
              << NC::fmt( r3.first, "%.10g" ) << " +- "
              << NC::fmt( r3.second, "%.6g" ) << std::endl;
    REQUIRE( r3.second > U::calcUeqWithUncertainty( u, ct, uerr,
                                                      noerr ).second );
    //Impossible cells:
    expectBadInput( [](){ U::cellMetric( 4.0, 4.0, 4.0, 150.0, 150.0, 150.0 ); } );
    expectBadInput( [](){ U::cellMetric( 4.0, -4.0, 4.0, 90.0, 90.0, 90.0 ); } );
    expectBadInput( [](){ U::cellMetric( 4.0, 4.0, 4.0, 90.0, 180.0, 90.0 ); } );
    //Known eigenvalues in a cubic cell (where Ucart=Ustd):
    const auto ev2 = U::calcUcartEigenvalues(
      U::convertUstdToUstar( { 1.0, 1.0, 1.0, 0.5, 0.0, 0.0 }, mc ), mc );
    std::cout << "  eigenvalues: " << NC::fmt( ev2[0], "%.10g" ) << ", "
              << NC::fmt( ev2[1], "%.10g" ) << ", "
              << NC::fmt( ev2[2], "%.10g" ) << std::endl;
    REQUIRE( NC::floateq( ev2[0], 0.5, 1e-12, 0.0 )
             && NC::floateq( ev2[1], 1.0, 1e-12, 0.0 )
             && NC::floateq( ev2[2], 1.5, 1e-12, 0.0 ) );
  }

  void testBasics()
  {
    std::cout << "Basics:" << std::endl;
    const U::Uij u{ 1.0, 2.0, 3.0, 4.0, 5.0, 6.0 };
    //y,x,-z swaps U11/U22 and maps (U13,U23) to (-U23,-U13):
    const auto r = U::applySymOpToUstar( NC::SymOp( std::string( "y,x,-z" ) ),
                                         u );
    std::cout << "  y,x,-z: " << str( u ) << " -> " << str( r ) << std::endl;
    REQUIRE( r == U::Uij( { 2.0, 1.0, 3.0, 4.0, -6.0, -5.0 } ) );
    REQUIRE( U::applySymOpToUstar( NC::SymOp(), u ) == u );
    REQUIRE( U::applySymOpToUstar( NC::SymOp( std::string( "-x,-y,-z" ) ),
                                   u ) == u );
    REQUIRE( U::maxAbs( { 0.1, -0.3, 0.2, 0.0, 0.0, 0.0 } ) == 0.3 );
    REQUIRE( U::maxAbs( U::Uij{} ) == 0.0 );
    REQUIRE( U::isPositiveDefinite( { 1.0, 1.0, 1.0, 0.0, 0.0, 0.0 } ) );
    REQUIRE( U::isPositiveDefinite( { 1.0, 1.0, 1.0, 0.9, 0.0, 0.0 } ) );
    REQUIRE( !U::isPositiveDefinite( { 1.0, 1.0, 1.0, 1.0, 0.0, 0.0 } ) );
    REQUIRE( U::isPositiveDefinite( { 1.0, 1.0, 1.0, 0.7, 0.7, 0.7 } ) );
    REQUIRE( !U::isPositiveDefinite( { 1.0, 1.0, 1.0, -0.7, -0.7, -0.7 } ) );
    REQUIRE( !U::isPositiveDefinite( { 1.0, -1.0, 1.0, 0.0, 0.0, 0.0 } ) );
    REQUIRE( !U::isPositiveDefinite( U::Uij{} ) );
  }

  void testDirectionalMSDs()
  {
    std::cout << "Directional MSDs:" << std::endl;
    const auto mt = U::cellMetric( 5.0, 6.0, 7.0, 80.0, 95.0, 100.0 );
    const auto us = U::convertUstdToUstar( { 0.012, 0.009, 0.015,
                                             0.002, 0.003, 0.001 }, mt );
    const auto d = U::directionalMSDs( us, mt );
    std::cout << "  " << d.size() << " directions" << std::endl;
    NC::StableSum sw, swm;
    const auto ev = U::calcUcartEigenvalues( us, mt );
    for ( auto& e : d ) {
      REQUIRE( e.second > 0.0 );
      REQUIRE( e.first >= ev[0] * ( 1.0 - 1e-12 )
               && e.first <= ev[2] * ( 1.0 + 1e-12 ) );
      sw.add( e.second );
      swm.add( e.second * e.first );
    }
    REQUIRE( NC::floateq( sw.sum(), 1.0, 1e-12, 0.0 ) );
    //The average of n^T Ucart n over all directions is Ueq:
    REQUIRE( NC::floateq( swm.sum(), U::calcUeqFromUstar( us, mt ),
                          1e-12, 0.0 ) );
    //Isotropic: the same in all directions:
    const auto mc = U::cellMetric( 4.0, 4.0, 4.0, 90.0, 90.0, 90.0 );
    for ( auto& e : U::directionalMSDs(
            U::convertUstdToUstar( { 0.01, 0.01, 0.01, 0.0, 0.0, 0.0 }, mc ),
            mc ) )
      REQUIRE( NC::floateq( e.first, 0.01, 1e-12, 0.0 ) );
  }

  void testSiteSymmetry()
  {
    std::cout << "Site symmetry:" << std::endl;
    const auto& pm = sgsym( "6:b" );//Pm, mirror plane y=0
    const auto m = U::cellMetric( 5.0, 5.4, 6.0, 90.0, 95.0, 90.0 );
    const U::Uij u{ 0.012, 0.009, 0.015, 0.002, 0.003, 0.001 };
    const U::Uij umirror{ 0.012, 0.009, 0.015, 0.0, 0.003, 0.0 };
    const NC::Vector onplane( 0.1, 0.0, 0.2 );
    //On the mirror plane, U12 and U23 must vanish:
    REQUIRE( uijeq( U::snapUstdToSiteSymmetry( pm, m, onplane, umirror, "O" ),
                    umirror ) );
    U::Uij u2 = umirror;
    u2[3] = 0.0003;//(2.5% of the largest component)
    const auto s2 = U::snapUstdToSiteSymmetry( pm, m, onplane, u2, "O" );
    std::cout << "  snapped " << str( u2 ) << " -> " << str( s2 ) << std::endl;
    REQUIRE( uijeq( s2, umirror ) );
    u2[3] = 0.0012;//(10%)
    expectBadInput( [&pm,&m,&onplane,&u2](){
      U::snapUstdToSiteSymmetry( pm, m, onplane, u2, "O" ); } );
    //Accepted within the rounding errors of the input:
    const U::Uij err{ 0.0005, 0.0005, 0.0005, 0.0005, 0.0005, 0.0005 };
    REQUIRE( uijeq( U::snapUstdToSiteSymmetry( pm, m, onplane, u2, "O",
                                               0.05, err ), umirror ) );
    //Also the relative tolerance can be changed:
    REQUIRE( uijeq( U::snapUstdToSiteSymmetry( pm, m, onplane, u2, "O",
                                               0.2 ), umirror ) );
    expectBadInput( [&pm,&m,&onplane](){
      U::snapUstdToSiteSymmetry( pm, m, onplane,
                                 { 0.012, -0.009, 0.015, 0.0, 0.003, 0.0 },
                                 "O" ); } );
    //General positions are unconstrained, also when an image differs by more
    //than one cell in a coordinate (here y: 0.8 -> -0.8, a difference of -1.6,
    //which a min(d,1-d) check on unwrapped differences mistakes for being on
    //the mirror plane):
    REQUIRE( uijeq( U::snapUstdToSiteSymmetry( pm, m, { 0.1, 0.3, 0.2 }, u, "O" ),
                    u ) );
    REQUIRE( uijeq( U::snapUstdToSiteSymmetry( pm, m, { 0.1, 0.8, 0.2 }, u, "O" ),
                    u ) );
    //Cubic site symmetry (m-3m at the origin of Fm-3m): isotropic only:
    const auto& fm3m = sgsym( "225" );
    const auto mc = U::cellMetric( 4.0, 4.0, 4.0, 90.0, 90.0, 90.0 );
    const U::Uij ucub{ 0.0100, 0.0101, 0.0099, 0.0002, 0.0, 0.0 };
    const auto sc = U::snapUstdToSiteSymmetry( fm3m, mc, { 0.0, 0.0, 0.0 },
                                               ucub, "Al" );
    std::cout << "  snapped " << str( ucub ) << " -> " << str( sc ) << std::endl;
    REQUIRE( uijeq( sc, { 0.01, 0.01, 0.01, 0.0, 0.0, 0.0 } ) );
    expectBadInput( [&fm3m,&mc](){
      U::snapUstdToSiteSymmetry( fm3m, mc, { 0.0, 0.0, 0.0 },
                                 { 0.010, 0.012, 0.010, 0.0, 0.0, 0.0 },
                                 "Al" ); } );
  }

  void testExactSnapping()
  {
    //Snapped tensors are exact fixed points: snapping again leaves them
    //bit-identical, and components which the site symmetry makes zero are
    //exactly zero. Random positive definite tensors at sites with
    //coordinates k/24 (many of them special positions) in all settings:
    std::cout << "Exact snapping:" << std::endl;
    NC::RandXRSRImpl rng( 7 );
    auto rnd = [&rng]()
    {
      return 1.0 - rng.generate();//in [0,1)
    };
    std::size_t ntensors = 0, nzeros = 0;
    for ( std::uint16_t hn = 1; hn <= 530; ++hn ) {
      const auto& sym = NC::SGSymmetry::get(
                             NC::SpaceGroup{ NC::SpaceGroupSettingIdx{ hn } } );
      using AC = NC::SGCellConstraints::AngleConstraint;
      using LC = NC::SGCellConstraints::LengthConstraint;
      const auto& cc = sym.cellConstraints();
      NC::CellParameters cp{ 5.0, cc.b == LC::Free ? 5.7 : 0.0,
                             cc.c == LC::Free ? 6.3 : 0.0,
                             ( cc.alpha == AC::Free
                               ? ( cc.beta == AC::EqualToAlpha ? 80.0 : 88.0 )
                               : 0.0 ),
                             cc.beta == AC::Free ? 95.0 : 0.0,
                             cc.gamma == AC::Free ? 101.0 : 0.0 };
      cc.complete( cp );
      const auto m = U::cellMetric( cp.a, cp.b, cp.c,
                                    cp.alpha, cp.beta, cp.gamma );
      for ( int isite = 0; isite < 10; ++isite ) {
        const NC::Vector site( std::floor( rnd() * 24 ) / 24.0,
                               std::floor( rnd() * 24 ) / 24.0,
                               std::floor( rnd() * 24 ) / 24.0 );
        //A.A^T + 0.004 I:
        double a[9];
        for ( auto& e : a )
          e = 0.1 * ( rnd() - 0.5 );
        auto aat = [&a]( int i, int j )
        {
          return a[3*i]*a[3*j] + a[3*i+1]*a[3*j+1] + a[3*i+2]*a[3*j+2];
        };
        const U::Uij u{ aat(0,0) + 0.004, aat(1,1) + 0.004, aat(2,2) + 0.004,
                        aat(0,1), aat(0,2), aat(1,2) };
        //(no tolerance on the symmetry breaking of the random input):
        const auto s1 = U::snapUstdToSiteSymmetry( sym, m, site, u, "X", 1e9 );
        const auto s2 = U::snapUstdToSiteSymmetry( sym, m, site, s1, "X" );
        ++ntensors;
        const double mx = U::maxAbs( s1 );
        for ( auto i : NC::ncrange( 6 ) ) {
          REQUIRE( s1[i] == s2[i] );
          REQUIRE( s1[i] == 0.0 || NC::ncabs( s1[i] ) > 1e-12 * mx );
          if ( s1[i] == 0.0 )
            ++nzeros;
        }
      }
    }
    REQUIRE( ntensors == 5300 && nzeros > 400 );
    std::cout << "  " << ntensors << " tensors in all settings: fixed points,"
              << " with exact zeros" << std::endl;
    //Hexagonal site symmetry (-6m2 at 2c of P6_3/mmc), with relations
    //U11=U22=2*U12 and U13=U23=0 holding exactly:
    const auto& p63mmc = sgsym( "194" );
    const auto mh = U::cellMetric( 3.0, 3.0, 5.0, 90.0, 90.0, 120.0 );
    const auto sh = U::snapUstdToSiteSymmetry( p63mmc, mh,
                                               { 1.0/3, 2.0/3, 0.25 },
                                               { 0.0101, 0.0099, 0.014,
                                                 0.0051, 0.0001, -0.0002 },
                                               "C" );
    std::cout << "  snapped at 194 2c: " << str( sh ) << std::endl;
    REQUIRE( sh[0] == sh[1] && sh[0] == 2.0 * sh[3] );
    REQUIRE( sh[4] == 0.0 && sh[5] == 0.0 );
    //A cell slightly breaking the constraints of the setting (a!=b in
    //P4/mmm) is still averaged, just not via the exact structure:
    const auto& p4mmm = sgsym( "123" );
    const auto mt = U::cellMetric( 4.0, 4.0 * ( 1.0 + 1e-13 ), 5.0,
                                   90.0, 90.0, 90.0 );
    const auto st = U::snapUstdToSiteSymmetry( p4mmm, mt, { 0.0, 0.0, 0.0 },
                                               { 0.0101, 0.0099, 0.014,
                                                 0.0002, 0.0, 0.0 }, "Al" );
    REQUIRE( uijeq( st, { 0.01, 0.01, 0.014, 0.0, 0.0, 0.0 } ) );
  }

  void testStructureOfAllSiteSymmetries()
  {
    //The invariant tensors of every possible site symmetry (any subgroup of
    //the point group of any setting, all generated by at most three
    //rotations) have the structure which snapUstdToSiteSymmetry imposes
    //exactly (cf. UijUtils::detail::uijStructureIsExact):
    using Rot = std::array<int,9>;
    auto rotOf = []( const NC::SymOp& op )
    {
      Rot r;
      for ( auto i : NC::ncrange( 3u ) )
        for ( auto j : NC::ncrange( 3u ) )
          r[3*i+j] = op.rot( i, j );
      return r;
    };
    std::set<std::set<Rot>> pointgroups;
    for ( std::uint16_t hn = 1; hn <= 530; ++hn ) {
      std::set<Rot> pg;
      const NC::SpaceGroup sg{ NC::SpaceGroupSettingIdx{ hn } };
      for ( auto& op : NC::SGSymmetry::get( sg ).operations() )
        pg.insert( rotOf( op ) );
      pointgroups.insert( pg );
    }
    std::set<std::set<Rot>> subgroups;
    for ( auto& pg : pointgroups ) {
      std::vector<NC::SymOp> rots;
      for ( auto& r : pg )
        rots.emplace_back( r, std::array<int,3>{ { 0, 0, 0 } } );
      auto closure = [&rotOf]( const std::vector<NC::SymOp>& gens )
      {
        std::vector<NC::SymOp> g{ NC::SymOp() };
        std::set<Rot> seen{ rotOf( g.front() ) };
        for ( std::size_t i = 0; i < g.size(); ++i ) {
          for ( auto& x : gens ) {
            const NC::SymOp y = g[i] * x;
            if ( seen.insert( rotOf( y ) ).second )
              g.push_back( y );
          }
        }
        return seen;
      };
      const std::size_t n = rots.size();
      for ( std::size_t a = 0; a < n; ++a )
        for ( std::size_t b = a; b < n; ++b )
          for ( std::size_t c = b; c < n; ++c )
            subgroups.insert( closure( { rots[a], rots[b], rots[c] } ) );
    }
    for ( auto& h : subgroups ) {
      std::vector<NC::SymOp> ops;
      for ( auto& r : h )
        ops.emplace_back( r, std::array<int,3>{ { 0, 0, 0 } } );
      std::vector<const NC::SymOp*> ptrs;
      for ( auto& op : ops )
        ptrs.push_back( &op );
      REQUIRE( U::detail::uijStructureIsExact(
                 NC::Span<const NC::SymOp* const>( ptrs.data(),
                                                   ptrs.data()
                                                   + ptrs.size() ) ) );
    }
    std::cout << "  " << subgroups.size() << " site symmetries (subgroups of "
              << pointgroups.size() << " point groups): exact structure"
              << std::endl;
  }

  void testOrbits()
  {
    std::cout << "Orbits:" << std::endl;
    const auto& pm = sgsym( "6:b" );
    const auto m = U::cellMetric( 5.0, 5.4, 6.0, 90.0, 95.0, 90.0 );
    const U::Uij u{ 0.012, 0.009, 0.015, 0.002, 0.003, 0.001 };
    const U::Uij uimg{ 0.012, 0.009, 0.015, -0.002, 0.003, -0.001 };
    //The mirror image (y -> -y) flips the signs of U12 and U23:
    const auto r = U::mapUstdToPosition( pm, m, { 0.1, 0.3, 0.2 },
                                         { 0.1, 0.7, 0.2 }, u );
    std::cout << "  mapped " << str( u ) << " -> " << str( r ) << std::endl;
    REQUIRE( uijeq( r, uimg ) );
    REQUIRE( uijeq( U::mapUstdToPosition( pm, m, { 0.1, 0.7, 0.2 },
                                          { 0.1, 0.3, 0.2 }, r ), u ) );
    //Also across cell boundaries:
    REQUIRE( uijeq( U::mapUstdToPosition( pm, m, { 0.1, 0.8, 0.2 },
                                          { 1.1, 0.2, -0.8 }, u ), uimg ) );
    REQUIRE( uijeq( U::mapUstdToPosition( pm, m, { 0.1, 0.3, 0.2 },
                                          { 0.1, 1.3, 0.2 }, u ), u ) );
    expectBadInput( [&pm,&m,&u](){
      U::mapUstdToPosition( pm, m, { 0.1, 0.3, 0.2 }, { 0.1, 0.4, 0.2 }, u );
    } );
    //An orbit given at each of its positions:
    const std::vector<NC::Vector> pos{ { 0.1, 0.3, 0.2 }, { 0.1, 0.7, 0.2 } };
    REQUIRE( uijeq( U::ustdOfOrbit( pm, m, pos, { u, uimg }, "O" ), u ) );
    expectBadInput( [&pm,&m,&pos,&u](){
      U::ustdOfOrbit( pm, m, pos, { u, u }, "O" ); } );
    //(the non-throwing variant gives the same result or message):
    {
      const auto tr = U::tryUstdOfOrbit( pm, m, pos, { u, uimg }, "O" );
      REQUIRE( tr.uij.has_value() && !tr.errorMsg.has_value() );
      REQUIRE( uijeq( tr.uij.value(), u ) );
      const auto tr2 = U::tryUstdOfOrbit( pm, m, pos, { u, u }, "O" );
      REQUIRE( !tr2.uij.has_value() && tr2.errorMsg.has_value() );
      std::cout << "  tryUstdOfOrbit: " << tr2.errorMsg.value() << std::endl;
    }
    //Small deviations are accepted (the first tensor is the result):
    U::Uij uimg2 = uimg;
    uimg2[3] = -0.0021;
    REQUIRE( uijeq( U::ustdOfOrbit( pm, m, pos, { u, uimg2 }, "O" ), u ) );
    //The first is also snapped to its site symmetry:
    const std::vector<NC::Vector> pos1{ { 0.1, 0.0, 0.2 } };
    U::Uij u3{ 0.012, 0.009, 0.015, 0.0003, 0.003, 0.0 };
    REQUIRE( uijeq( U::ustdOfOrbit( pm, m, pos1, { u3 }, "O" ),
                    { 0.012, 0.009, 0.015, 0.0, 0.003, 0.0 } ) );
  }
}

namespace {
  void testContraction()
  {
    //Results printed with all digits, to catch dependence on FP contraction
    //(e.g. with "ncdevtool sb -X fma"), for pseudo-random triclinic cells
    //and tensors:
    std::cout << "Contraction independence:" << std::endl;
    NC::RandXRSRImpl rng( 12345 );
    auto rnd = [&rng]() {
      return 1.0 - rng.generate();//[0,1)
    };
    for ( int i = 0; i < 6; ++i ) {
      //(inputs with explicit FMA, to be independent of contraction too):
      auto lin = [&rnd]( double x0, double w ) {
        return NC::ncfma( w, rnd(), x0 );
      };
      const double a = lin( 3.0, 5.0 ), b = lin( 3.0, 5.0 );
      const double c = lin( 3.0, 5.0 );
      const double al = lin( 70.0, 40.0 ), be = lin( 70.0, 40.0 );
      const double ga = lin( 70.0, 40.0 );
      const auto m = U::cellMetric( a, b, c, al, be, ga );
      const double d = lin( 0.01, 0.01 );
      const double f1 = lin( 0.8, 0.4 ), f2 = lin( 0.8, 0.4 );
      const double o1 = lin( -0.001, 0.002 ), o2 = lin( -0.001, 0.002 );
      const double o3 = lin( -0.001, 0.002 );
      const U::Uij ustd{ d, d * f1, d * f2, o1, o2, o3 };
      const auto ust = U::convertUstdToUstar( ustd, m );
      const auto ev = U::calcUcartEigenvalues( ust, m );
      const double ueq = U::calcUeqFromUstar( ust, m );
      std::cout << "  Ueq " << NC::fmt( ueq, "%.17g" )
                << ", eigenvalues " << NC::fmt( ev[0], "%.17g" ) << ' '
                << NC::fmt( ev[1], "%.17g" ) << ' ' << NC::fmt( ev[2], "%.17g" )
                << std::endl;
    }
    //Singular, with leading minor x*x-x*x, exactly the rounding error of x*x
    //with explicit FMA (sometimes positive), but 0 if evaluated without:
    for ( double x : { 0.1, 0.3, 0.7, 1.1 } ) {
      const U::Uij u{ x, x, 1.0, x, 0.0, 0.0 };
      std::cout << "  positive definite (x=" << x << "): "
                << ( U::isPositiveDefinite( u ) ? "yes" : "no" ) << std::endl;
    }
  }
}

int main()
{
  testConversions();
  testBasics();
  testDirectionalMSDs();
  testSiteSymmetry();
  testExactSnapping();
  testStructureOfAllSiteSymmetries();
  testOrbits();
  testContraction();
  return 0;
}
