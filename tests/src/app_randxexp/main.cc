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


#include "NCrystal/internal/utils/NCRandUtils.hh"
#include "NCrystal/interfaces/NCRNG.hh"
#include "NCrystal/internal/utils/NCMath.hh"
#include "NCrystal/internal/utils/NCGaussLegendre.hh"
#include <iostream>

namespace NC = NCrystal;

#define REQUIRE(x) nc_assert_always(x)

namespace {
  //Integrals of x^n*exp(-x) over [a,b] (n>=1), by quadrature (closed
  //forms cancel badly for narrow intervals):
  double moment( unsigned n, double a, double b )
  {
    return NC::integrateGaussLegendre( [n]( double x )
                                       { return std::pow( x, double( n ) )
                                           * std::exp( -x ); },
                                       a, b, 24, 64 );
  }
}

int main()
{
  //Mean and second moment of samples from x*exp(-x) on [a,b] against the
  //exact values, for intervals covering all methods (peak at x=1 left of,
  //right of, inside wide and inside narrow intervals):
  auto rng = NC::createBuiltinRNG( 123 );
  const std::vector<NC::PairDD> intervals = {
    { 0.0, 1e-6 }, { 0.0, 0.5 }, { 0.2, 0.9 }, { 0.999, 1.0 }, { 1.0, 1.001 },
    { 1.5, 4.0 }, { 3.0, 50.0 }, { 0.9, 1.1 }, { 0.5, 2.0 }, { 0.0, 10.0 },
    { 1e-3, 200.0 } };
  const unsigned long n = 400000;
  for ( auto& ab : intervals ) {
    const double a = ab.first, b = ab.second;
    NC::StableSum s1, s2;
    for ( unsigned long i = 0; i < n; ++i ) {
      const double x = NC::randXExpMinusX( *rng, a, b );
      REQUIRE( x >= a && x <= b );
      s1.add( x );
      s2.add( x * x );
    }
    const double m0 = moment( 1, a, b );
    const double mean = moment( 2, a, b ) / m0;
    const double mean2 = moment( 3, a, b ) / m0;
    const double mean4 = moment( 5, a, b ) / m0;
    const double dev = ( s1.sum() / n - mean ) / std::sqrt( ( mean2 - mean * mean ) / n );
    const double dev2 = ( s2.sum() / n - mean2 ) / std::sqrt( ( mean4 - mean2 * mean2 ) / n );
    REQUIRE( NC::ncabs( dev ) < 5.0 );
    REQUIRE( NC::ncabs( dev2 ) < 5.0 );
    std::cout << "randXExpMinusX on [" << a << ", " << b
              << "]: mean and second moment within 5 sigma of the exact values"
              << std::endl;
  }
}
