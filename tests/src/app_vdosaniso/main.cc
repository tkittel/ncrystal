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


// Tests DisplacementShapes and rangeOfOrder (NCVDOSAniso.hh). Edges are
// checked against an independent reference of the direction-averaged weight
// (fine quadrature; triaxial shapes as a phi-average of uniaxial integrals,
// without elliptic integrals): each edge must lie within the requested
// accuracy outside the crossing with eps*R*f(n,n), R being the closed-form
// lower bound on max fbar/f(n,n) (re-implemented here), and R itself must not
// exceed fbar/f(n,n) at the point where it is evaluated. With several
// shapes, the range is the union of the ranges of the individual shapes.

#include "NCrystal/internal/vdos/NCVDOSAniso.hh"
#include "NCrystal/internal/vdos/NCVDOSUtils.hh"
#include "NCrystal/internal/utils/NCMath.hh"
#include "NCrystal/internal/utils/NCGaussLegendre.hh"
#include <iostream>

namespace NC = NCrystal;
namespace NCV = NCrystal::VDOS;

#define REQUIRE(x) nc_assert_always(x)

namespace {

  using L3 = NC::UijShape;

  double logRho( double s, double nd )
  {
    return nd * std::log( s / nd ) - ( s - nd );
  }

  //Root of monotonic f on [a,b] by bisection:
  template<class F>
  double bisect( const F& f, double a, double b )
  {
    const bool neg = f( a ) < 0.0;
    for ( int i = 0; i < 300; ++i ) {
      const double m = 0.5 * ( a + b );
      if ( ( f( m ) < 0.0 ) == neg ) a = m; else b = m;
    }
    return 0.5 * ( a + b );
  }

  //Reference int_0^1 f(x*(lp+(lz-lp)mu^2),n)/f(n,n) dmu: window where the
  //integrand is above e^-60 of its max, 64 panels (uniform in lambda) of
  //20-point Gauss-Legendre in mu.
  double refUniaxial( double x, double nd, double lp, double lz )
  {
    const double la = std::min( lp, lz ), lb = std::max( lp, lz );
    const double spk = std::min( std::max( nd, x * la ), x * lb );
    const double lmax = logRho( spk, nd );
    auto f = [&]( double s ) { return logRho( s, nd ) - ( lmax - 60.0 ); };
    double slo = x * la, shi = x * lb;
    if ( spk > slo && f( slo ) < 0.0 ) slo = bisect( f, slo, spk );
    if ( spk < shi && f( shi ) < 0.0 ) shi = bisect( f, spk, shi );
    const double dl = lz - lp;
    //mu at s, snapped to the exact ends (s/x-lp has no precision left for
    //nearly isotropic shapes):
    const double sa0 = x * la, sb0 = x * lb;
    auto s2mu = [&]( double s )
    {
      if ( s <= sa0 ) return ( lp == la ? 0.0 : 1.0 );
      if ( s >= sb0 ) return ( lp == la ? 1.0 : 0.0 );
      return std::sqrt( std::min( 1.0, std::max( 0.0, ( s / x - lp ) / dl ) ) );
    };
    constexpr unsigned np = 64;
    double sum = 0.0;
    for ( unsigned i = 0; i < np; ++i ) {
      double a = s2mu( i == 0 ? slo : slo + ( shi - slo ) * i / np );
      double b = s2mu( i + 1 == np ? shi : slo + ( shi - slo ) * ( i + 1 ) / np );
      sum += NC::integrateGaussLegendre( [&]( double mu )
      {
        return std::exp( logRho( x * ( lp + dl * mu * mu ), nd ) - lmax );
      }, std::min( a, b ), std::max( a, b ), 20 );
    }
    return lmax + std::log( sum );
  }

  //Reference log(fbar/f(n,n)) of one shape (triaxial: midpoint rule in phi
  //of uniaxial integrals, which converges exponentially):
  double refShape( double x, double nd, const L3& l )
  {
    if ( l[0] == l[2] )
      return logRho( x, nd );
    if ( l[0] == l[1] )
      return refUniaxial( x, nd, l[0], l[2] );
    if ( l[1] == l[2] )
      return refUniaxial( x, nd, l[2], l[0] );
    const unsigned nphi = 48 + static_cast<unsigned>( 0.3 * x * ( l[1] - l[0] ) );
    std::vector<double> lv( nphi );
    double lmax = -NC::kInfinity;
    for ( unsigned i = 0; i < nphi; ++i ) {
      const double phi = ( i + 0.5 ) * NC::kPi * 0.5 / nphi;
      const double c = std::cos( phi ), s = std::sin( phi );
      lv[i] = refUniaxial( x, nd, l[0] * c * c + l[1] * s * s, l[2] );
      lmax = std::max( lmax, lv[i] );
    }
    double sum = 0.0;
    for ( auto v : lv )
      sum += std::exp( v - lmax );
    return lmax + std::log( sum / nphi );
  }




  //The closed-form lower bound on log(max fbar/f(n,n)) of one shape, and the
  //point x0 where it bounds fbar:
  double logRlb( const L3& l, double nd, double& x0 )
  {
    const double lmid = 0.5 * ( l[0] + l[2] );
    x0 = nd / lmid;
    if ( l[0] == l[2] )
      return 0.0;
    const double pmin
      = 0.5 / std::sqrt( ( l[2] - l[0] ) * std::max( l[1] - l[0], l[2] - l[1] ) );
    const double la = std::max( l[0], lmid * ( 1.0 - 1.0 / std::sqrt( nd ) ) );
    const double lb = std::min( l[2], lmid * ( 1.0 + 1.0 / std::sqrt( nd ) ) );
    return std::log( pmin * ( lb - la ) )
      + std::min( logRho( x0 * la, nd ), logRho( x0 * lb, nd ) );
  }


  //Per-entry threshold: log(eps) plus the entry's own closed-form R bound:
  double entryThreshold( const L3& l, double nd, double eps )
  {
    double x0;
    return std::log( eps ) + logRlb( l, nd, x0 );
  }
  //All entries are at or below their own thresholds at x:
  bool allBelow( const NCV::DisplacementShapes& sh, double x, double nd,
                 double eps, double tol )
  {
    for ( auto& e : sh.entries() )
      if ( refShape( x, nd, e.l ) > entryThreshold( e.l, nd, eps ) + tol )
        return false;
    return true;
  }
  //Some entry reaches its own threshold at x:
  bool someReaches( const NCV::DisplacementShapes& sh, double x, double nd,
                    double eps, double tol )
  {
    for ( auto& e : sh.entries() )
      if ( refShape( x, nd, e.l ) >= entryThreshold( e.l, nd, eps ) - tol )
        return true;
    return false;
  }

  unsigned s_ncases = 0;

  void checkCase( const NCV::DisplacementShapes& sh, unsigned n, double eps,
                  double acc )
  {
    const double nd = n;
    const auto r = NCV::rangeOfOrder( sh, n, eps, acc );
    REQUIRE( r.first > 0.0 && r.second > r.first );
    for ( auto& e : sh.entries() ) {
      //The R bound holds where it is evaluated:
      double x0;
      REQUIRE( logRlb( e.l, nd, x0 ) <= refShape( x0, nd, e.l ) + 1e-9 );
    }
    //At each edge, every shape is below its own threshold, and some shape
    //reaches its threshold just inside it:
    const double slack = 3.0 * acc + 1e-11;
    REQUIRE( allBelow( sh, r.first, nd, eps, 1e-9 ) );
    REQUIRE( someReaches( sh, r.first * ( 1.0 + slack ), nd, eps, 1e-6 ) );
    REQUIRE( allBelow( sh, r.second, nd, eps, 1e-9 ) );
    REQUIRE( someReaches( sh, r.second * ( 1.0 - slack ), nd, eps, 1e-6 ) );
    ++s_ncases;
  }

  //Shapes from eigenvalues in any order and scale (passed as UijShape):
  NCV::DisplacementShapes mk( std::vector<NCV::DisplacementShapes::Entry> v )
  {
    for ( auto& e : v ) {
      NC::UijEigenvalues ev( e.l.array() );
      std::sort( ev.begin(), ev.end() );
      e.l = ev.toShape();
    }
    return NCV::DisplacementShapes( std::move( v ) );
  }

  void testShapes()
  {
    //Eigenvalues equal up to numerical noise are snapped together:
    {
      auto sn = mk( { { 1.0, { 1.0, 1.0 + 1e-13, 2.0 } } } );
      REQUIRE( sn.entries()[0].l[0] == sn.entries()[0].l[1] );
      auto sn2 = mk( { { 1.0, { 1.0, 1.0 + 1e-13, 1.0 - 1e-13 } } } );
      REQUIRE( sn2.isotropic() );
      auto nosn = mk( { { 1.0, { 1.0, 1.0 + 1e-8, 2.0 } } } );
      REQUIRE( nosn.entries()[0].l[0] != nosn.entries()[0].l[1] );
    }
    //Canonical: sorted, rescaled to sum 3, merged, weights normalised, and
    //independent of the input order:
    auto a = mk( { { 2.0, { 3.0, 1.0, 2.0 } }, { 1.0, { 5.0, 5.0, 5.0 } },
                   { 1.0, { 2.0, 4.0, 6.0 } } } );
    auto b = mk( { { 1.0, { 6.0, 2.0, 4.0 } }, { 1.0, { 1.0, 1.0, 1.0 } },
                   { 2.0, { 1.0, 2.0, 3.0 } } } );
    REQUIRE( a.entries().size() == 2 && b.entries().size() == 2 );
    for ( unsigned i = 0; i < 2; ++i ) {
      REQUIRE( a.entries()[i].weight == b.entries()[i].weight );
      REQUIRE( a.entries()[i].l == b.entries()[i].l );
    }
    REQUIRE( a.entries()[0].weight == 0.75 );
    REQUIRE( a.entries()[0].l == ( L3{ 0.5, 1.0, 1.5 } ) );
    REQUIRE( a.entries()[1].l == ( L3{ 1.0, 1.0, 1.0 } ) );
    REQUIRE( !a.isotropic() );
    REQUIRE( mk( { { 1.0, { 2.0, 2.0, 2.0 } }, { 3.0, { 7.0, 7.0, 7.0 } } } )
             .isotropic() );
    std::cout << "DisplacementShapes ok" << std::endl;

    //Isotropic shapes give exactly the isotropic ranges:
    auto iso = mk( { { 1.0, { 1.0, 1.0, 1.0 } } } );
    for ( unsigned n : { 1u, 7u, 100u, 3000u } )
      for ( double eps : { 1e-6, 1e-13 } )
        for ( double acc : { 1e-13, 1e-5 } ) {
          const auto r1 = NCV::rangeOfOrder( iso, n, eps, acc );
          const auto r2 = NCV::rangeXNexpMX( n, eps, acc );
          REQUIRE( r1.first == r2.first && r1.second == r2.second );
        }
    std::cout << "isotropic ranges ok" << std::endl;
  }

}

int main()
{
  testShapes();
  const std::vector<std::vector<NCV::DisplacementShapes::Entry>> shapes = {
    { { 1.0, { 1.0, 1.0, 1.0 + 1e-9 } } },
    { { 1.0, { 1.0, 1.0, 1.5 } } },
    { { 1.0, { 1.0, 1.0, 4.0 } } },
    { { 1.0, { 1.0, 1.0, 100.0 } } },
    { { 1.0, { 1.0, 1.0, 1e4 } } },
    { { 1.0, { 1.0, 1.0 + 1e-9, 1.0 + 1e-9 } } },
    { { 1.0, { 1.0, 3.0, 3.0 } } },
    { { 1.0, { 1.0, 100.0, 100.0 } } },
    { { 1.0, { 1.0, 1e4, 1e4 } } },
    { { 1.0, { 1.0, 1.01, 1.02 } } },
    { { 1.0, { 1.0, 2.0, 4.0 } } },
    { { 1.0, { 1.0, 1.0 + 1e-10, 3.0 } } },
    { { 1.0, { 1.0, 3.0 - 1e-10, 3.0 } } },
    { { 1.0, { 1.0, 10.0, 100.0 } } },
    { { 0.7, { 1.0, 2.0, 4.0 } }, { 0.3, { 1.0, 1.0, 1.0 } } },
    { { 0.5, { 1.0, 1.0, 10.0 } }, { 0.5, { 10.0, 10.0, 1.0 } } },
    { { 1e-6, { 1.0, 1.0, 50.0 } }, { 1.0, { 1.0, 1.0, 1.2 } } }
  };
  for ( auto& v : shapes ) {
    auto sh = mk( v );
    const bool tri = ( sh.entries().size() == 1
                       && sh.entries()[0].l[0] != sh.entries()[0].l[1]
                       && sh.entries()[0].l[1] != sh.entries()[0].l[2] );
    for ( unsigned n : { 1u, 3u, 30u, 300u, 3000u } ) {
      if ( tri && n > 300 )
        continue;//the phi-average reference gets too slow
      for ( double eps : { 1e-6, 1e-13 } )
        for ( double acc : { 1e-13, 1e-5 } )
          checkCase( sh, n, eps, acc );
    }
  }
  //Large eps, where fbar of strongly anisotropic shapes can cross the
  //threshold four times (exercising the search used in that case):
  const std::vector<std::vector<NCV::DisplacementShapes::Entry>> shapes4 = {
    { { 1.0, { 1.0, 1.0, 100.0 } } },
    { { 1.0, { 1.0, 1.0, 1e4 } } },
    { { 1.0, { 1.0, 2.0, 30.0 } } },
    { { 1.0, { 1.0, 1.2, 8.0 } } },
    { { 1.0, { 1.0, 100.0, 1e4 } } }
  };
  for ( auto& v : shapes4 ) {
    auto sh = mk( v );
    for ( unsigned n : { 3u, 10u, 30u } )
      for ( double eps : { 0.9, 0.5, 0.2 } )
        checkCase( sh, n, eps, 1e-13 );
  }
  std::cout << "checked " << s_ncases << " edge cases against the reference"
            << std::endl;
  return 0;
}
