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

// Tests NC::ncdawson (NCMath.hh): accuracy vs. mpmath reference values, the
// ODE D'=1-2xD, the maximum, limits, symmetry, special values, absence of FP
// exceptions, and a table of exact output bit patterns (the function is meant
// to be bit-identical on all platforms).

#include "NCrystal/internal/utils/NCMath.hh"
#include <iostream>
#include <iomanip>
#include <cfenv>

namespace NC = NCrystal;

#define REQUIRE(x) nc_assert_always(x)

namespace {

  std::uint64_t bits( double x )
  {
    std::uint64_t b;
    std::memcpy( &b, &x, sizeof(b) );
    return b;
  }

  //Number of representable doubles between a and b (+0 and -0 are equal):
  std::uint64_t ulpdist( double a, double b )
  {
    auto key = []( double x )
    {
      const std::uint64_t bx = bits( x );
      const std::uint64_t sgn = std::uint64_t(1) << 63;
      return ( bx & sgn ) ? sgn - ( bx & ~sgn ) : sgn + bx;
    };
    const std::uint64_t ka( key(a) ), kb( key(b) );
    return ka > kb ? ka - kb : kb - ka;
  }

  struct RefVal { double x, d; };

  //Generated with "sb_ncdev_gen_ncdawson_approx --testref":
  const RefVal refvals[] = {
    //{ x, D(x) }, mpmath values rounded to nearest:
    { 4.9406564584124654e-324, 4.9406564584124654e-324 },
    { 1e-300, 1e-300 },
    { 9.9999999999999995e-21, 9.9999999999999995e-21 },
    { 1e-08, 1e-08 },
    { 0.001, 0.00099999933333359999 },
    { 0.0625, 0.062337493612898941 },
    { 0.10000000000000001, 0.09933599239785286 },
    { 0.25, 0.23983916356289822 },
    { 0.5, 0.42443638350202229 },
    { 0.75, 0.52301276774451821 },
    { 0.90000000000000002, 0.54072431872629867 },
    { 0.92413887300459174, 0.54104422463518165 },
    { 0.94999999999999996, 0.54068819076210306 },
    { 0.99999999999999989, 0.5380795069127684 },
    { 1.0, 0.5380795069127684 },
    { 1.0000000000000002, 0.5380795069127684 },
    { 1.25, 0.49582707396432613 },
    { 1.5, 0.42824907108539861 },
    { 1.75, 0.35943642067174292 },
    { 2.0, 0.30134038892379195 },
    { 2.5, 0.22308372216743549 },
    { 3.0, 0.1782710306105583 },
    { 3.5, 0.14962159308075648 },
    { 4.0, 0.12934800123600512 },
    { 4.5, 0.11408861022682498 },
    { 5.0, 0.10213407442427684 },
    { 5.5, 0.092493232310754764 },
    { 5.9999999999999991, 0.084542688974543867 },
    { 6.0, 0.084542688974543853 },
    { 6.0000000000000009, 0.084542688974543839 },
    { 7.0, 0.072180974658236294 },
    { 8.0, 0.063000198707553384 },
    { 10.0, 0.050253847187598531 },
    { 15.0, 0.033407906808639226 },
    { 30.0, 0.016675941401059175 },
    { 100.0, 0.0050002500375093779 },
    { 1000.0, 0.00050000025000037501 },
    { 100000.0, 5.0000000002499996e-06 },
    { 10000000000.0, 5.0000000000000002e-11 },
    { 1099511627775.9998, 4.5474735088646422e-13 },
    { 1099511627776.0, 4.5474735088646412e-13 },
    { 1000000000000000.0, 5.0000000000000004e-16 },
    { 1e+100, 5.0000000000000001e-101 },
    { 9.9999999999999997e+199, 4.9999999999999999e-201 },
    { 1.0000000000000001e+300, 5.0000000000000001e-301 },
    { 1.7976931348623157e+308, 2.7813423231340017e-309 },
    { -0.5, -0.42443638350202229 },
    { -0.75, -0.52301276774451821 },
    { -0.90000000000000002, -0.54072431872629867 },
    { -0.92413887300459174, -0.54104422463518165 },
    { -0.94999999999999996, -0.54068819076210306 },
    { -0.99999999999999989, -0.5380795069127684 },
    { -1.0, -0.5380795069127684 },
    { -1.0000000000000002, -0.5380795069127684 },
    { -1.25, -0.49582707396432613 },
    { -1.5, -0.42824907108539861 },
    { -1.75, -0.35943642067174292 },
    { -2.0, -0.30134038892379195 },
    { -2.5, -0.22308372216743549 },
    { -3.0, -0.1782710306105583 },
    { -3.5, -0.14962159308075648 },
    { -4.0, -0.12934800123600512 },
    { -4.5, -0.11408861022682498 },
    { -5.0, -0.10213407442427684 },
    { -5.5, -0.092493232310754764 },
    { -5.9999999999999991, -0.084542688974543867 },
    { -6.0, -0.084542688974543853 },
    { -6.0000000000000009, -0.084542688974543839 },
    { -7.0, -0.072180974658236294 },
    { -8.0, -0.063000198707553384 },
    { -10.0, -0.050253847187598531 },
  };

  void testRefValues()
  {
    std::uint64_t worst(0);
    for ( auto& r : refvals )
      worst = std::max( worst, ulpdist( NC::ncdawson( r.x ), r.d ) );
    std::cout << "Reference values: " << sizeof(refvals)/sizeof(RefVal)
              << " points, worst ULP: " << worst << std::endl;
    REQUIRE( worst <= 1 );
  }

  void testODE()
  {
    //D'(x)=1-2xD(x), with D' from a central difference:
    const double xs[] = { 0.05, 0.3, 0.7, 0.99, 1.0, 1.5, 2.0, 2.7, 3.3,
                          4.1, 5.0, 5.9, 6.0, 6.5, 9.0, 20.0, 150.0 };
    double worst = 0.0;
    for ( auto x : xs ) {
      const double h = 1e-5 * x;
      const double dfd = ( NC::ncdawson( x + h ) - NC::ncdawson( x - h ) )
                         / ( ( x + h ) - ( x - h ) );
      const double dode = 1.0 - 2.0 * x * NC::ncdawson( x );
      //Scale: the two terms of 1-2xD:
      const double err = std::fabs( dfd - dode ) / ( 1.0 + 2.0 * x * 0.55 );
      worst = std::max( worst, err );
      REQUIRE( err < 1e-8 );
    }
    std::cout << "ODE check at " << sizeof(xs)/sizeof(double)
              << " points OK" << std::endl;
  }

  void testMaximum()
  {
    //Unique maximum at xm~0.924139, where 2*xm*D(xm)=1:
    double xm(0.0), dm(0.0);
    for ( double x = 0.0; x < 3.0; x += 1e-5 ) {
      const double d = NC::ncdawson( x );
      if ( d > dm ) {
        dm = d;
        xm = x;
      }
    }
    REQUIRE( std::fabs( xm - 0.9241388730 ) < 2e-5 );
    REQUIRE( NC::floateq( dm, 0.5410442246, 1e-9, 0.0 ) );
    REQUIRE( NC::ncdawson( 0.9 ) < dm && NC::ncdawson( 0.95 ) < dm );
    std::cout << "Maximum D=" << NC::fmt( dm, "%.10g" ) << " at x="
              << NC::fmt( xm, "%.5f" ) << std::endl;
  }

  void testLimits()
  {
    //D(x)/x -> 1 for x -> 0:
    for ( int i = 1; i <= 1074; ++i ) {
      const double x = std::ldexp( 1.0, -i );
      const double r = NC::ncdawson( x ) / x;
      REQUIRE( r <= 1.0 );
      REQUIRE( std::fabs( r - 1.0 ) <= 0.67 * x * x + 1e-16 );
      if ( i >= 28 )
        REQUIRE( NC::ncdawson( x ) == x );
    }
    //2xD(x) -> 1 for x -> inf (until 1/(2x) underflows):
    for ( int i = 3; i <= 1021; ++i ) {
      const double x = std::ldexp( 1.0, i );
      const double u = std::ldexp( 1.0, -2 * i );//1/x^2
      const double r = 2.0 * x * NC::ncdawson( x );
      REQUIRE( r >= 1.0 );
      REQUIRE( r - 1.0 <= 0.5 * u * ( 1.0 + 2.0 * u ) + 2.3e-16 );
    }
    std::cout << "Limits D(x)/x->1 and 2xD(x)->1 OK" << std::endl;
  }

  void testProperties()
  {
    unsigned n(0);
    //Exact odd symmetry, positivity, and monotonicity away from the maximum
    //(steps large enough to see the slope):
    double prev = -1.0;
    for ( double x = 0.0; x < 40.0; x += 0.000913 ) {
      const double d = NC::ncdawson( x );
      REQUIRE( bits( NC::ncdawson( -x ) ) == bits( -d ) );
      REQUIRE( d >= 0.0 && d < 0.5411 );
      if ( x < 0.9 )
        REQUIRE( d > prev );
      else if ( x > 0.95 )
        REQUIRE( d < prev );
      prev = d;
      ++n;
    }
    //No jumps at the region boundaries (D varies by <1ULP per step there):
    const double edges[] = { 1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 1099511627776.0 };
    for ( auto edge : edges ) {
      double x = edge;
      for ( int i = 0; i < 100; ++i )
        x = std::nextafter( x, 0.0 );
      double dprev = NC::ncdawson( x );
      for ( int i = 0; i < 200; ++i ) {
        x = std::nextafter( x, NC::kInfinity );
        const double d = NC::ncdawson( x );
        REQUIRE( ulpdist( d, dprev ) <= 2 );
        dprev = d;
        ++n;
      }
    }
    std::cout << "Checked properties at " << n << " points" << std::endl;
  }

  void testSpecialValues()
  {
    const double inf = NC::kInfinity;
    const double nan = std::numeric_limits<double>::quiet_NaN();
    const double dmin = std::numeric_limits<double>::denorm_min();
    const double dmax = std::numeric_limits<double>::max();
    std::feclearexcept( FE_ALL_EXCEPT );
    REQUIRE( bits( NC::ncdawson( 0.0 ) ) == bits( 0.0 ) );
    REQUIRE( bits( NC::ncdawson( -0.0 ) ) == bits( -0.0 ) );
    REQUIRE( bits( NC::ncdawson( inf ) ) == bits( 0.0 ) );
    REQUIRE( bits( NC::ncdawson( -inf ) ) == bits( -0.0 ) );
    REQUIRE( std::isnan( NC::ncdawson( nan ) ) );
    REQUIRE( std::isnan( NC::ncdawson( -nan ) ) );
    REQUIRE( NC::ncdawson( dmin ) == dmin );
    REQUIRE( NC::ncdawson( -dmin ) == -dmin );
    //Subnormal results for the largest x:
    REQUIRE( NC::ncdawson( dmax ) > 0.0 );
    REQUIRE( NC::ncdawson( dmax ) < std::numeric_limits<double>::min() );
    REQUIRE( NC::ncdawson( -dmax ) == -NC::ncdawson( dmax ) );
    //No overflow/invalid/divbyzero raised anywhere (underflow/inexact are
    //expected and fine):
    for ( double x = -50.0; x < 50.0; x += 0.0123 )
      (void)NC::ncdawson( x );
    for ( int i = -1074; i <= 1023; ++i ) {
      (void)NC::ncdawson( std::ldexp( 1.7, i ) );
      (void)NC::ncdawson( -std::ldexp( 1.7, i ) );
    }
    REQUIRE( !std::fetestexcept( FE_INVALID | FE_DIVBYZERO | FE_OVERFLOW ) );
    std::cout << "Special values and FP exceptions OK" << std::endl;
  }

  void printBitPatterns()
  {
    //Exact output bits at points in all regions (catches any platform
    //dependency):
    const double xs[] = { 1e-300, -3e-9, 0.123, -0.25, 0.6, 0.9241,
                          0.9999, 1.0, -1.3, 1.9, 2.6, -3.3, 4.4, 5.5,
                          5.999, 6.0, -7.7, 13.7, 123.4, 5.6e7, 1e15,
                          -1e200, 1e308 };
    std::cout << "Bit patterns of ncdawson(x):" << std::endl;
    for ( auto x : xs ) {
      std::cout << "  x=" << std::setw(7) << x << " : 0x"
                << std::hex << std::setfill('0')
                << std::setw(16) << bits( NC::ncdawson( x ) )
                << std::dec << std::setfill(' ') << std::endl;
    }
  }

}

int main()
{
  testRefValues();
  testODE();
  testMaximum();
  testLimits();
  testProperties();
  testSpecialValues();
  printBitPatterns();
  return 0;
}
