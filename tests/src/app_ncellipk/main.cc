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


// Tests NC::ncellipkc (NCMath.hh): accuracy vs. mpmath reference values over
// the full range of the complementary parameter, the limits, and monotonicity.

#include "NCrystal/internal/utils/NCMath.hh"
#include "NCrystal/internal/utils/NCString.hh"
#include <iostream>

namespace NC = NCrystal;

#define REQUIRE(x) nc_assert_always(x)

namespace {

  struct RefVal { double mc, k; };
  //K(m=1-mc) from mpmath (40 digits) at the exact double values of mc:
  const RefVal s_ref[] = {
    { 1, 1.570796326794896619231322 },
    { 0.999, 1.571189246923344418671065 },
    { 0.9, 1.612441348720219388415493 },
    { 0.75, 1.685750354812596042871204 },
    { 0.5, 1.85407467730137191843385 },
    { 0.3, 2.075363135292469160217642 },
    { 0.123456789, 2.479386165587853321414548 },
    { 0.1, 2.578092113348173162082553 },
    { 0.01, 3.695637362989874667516871 },
    { 1e-3, 4.841132560550297019948166 },
    { 1e-5, 7.142772450581778149216518 },
    { 1e-8, 10.59663475708766030979426 },
    { 1e-12, 15.20180491908771518422886 },
    { 1e-16, 19.80697510507225657160388 },
    { 1e-30, 35.92507075603057583743613 },
    { 1e-100, 116.5155490108221748097381 },
    { 1e-300, 346.7740583102267432090036 },
    { 5e-324, 373.6063303218105217758881 }
  };

}

int main()
{
  double worst = 0.0;
  for ( const auto& r : s_ref ) {
    const double k = NC::ncellipkc( r.mc );
    const double relerr = NC::ncabs( k / r.k - 1.0 );
    worst = NC::ncmax( worst, relerr );
    std::cout << "ncellipkc(" << NC::fmt( r.mc ) << ") = " << NC::fmt( k )
              << std::endl;
    REQUIRE( relerr < 5e-16 );
  }
  std::cout << "worst relative error below 5e-16: "
            << ( worst < 5e-16 ? "yes" : "no" ) << std::endl;

  //Limits and monotonicity (K decreases with mc):
  REQUIRE( NC::ncellipkc( 0.0 ) == NC::kInfinity );
  REQUIRE( NC::ncellipkc( 1.0 ) == NC::kPi * 0.5 );
  double prev = NC::kInfinity;
  for ( int i = -3000; i <= 0; ++i ) {
    const double mc = std::pow( 10.0, i * 0.1 );
    const double k = NC::ncellipkc( mc );
    REQUIRE( std::isfinite( k ) && k <= prev );
    prev = k;
  }
  std::cout << "limits and monotonicity ok" << std::endl;
  return 0;
}
