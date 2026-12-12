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

#include "NCrystal/internal/vdos/NCVDOSGn.hh"
#include "NCrystal/internal/vdos/NCVDOSEval.hh"
#include "NCrystal/internal/utils/NCMath.hh"
#include "NCrystal/internal/utils/NCRandUtils.hh"
#include <iostream>

namespace NC = NCrystal;
namespace NCV = NCrystal::VDOS;

#define REQUIRE(x) nc_assert_always(x)

namespace {

  struct Moments { double norm, mean, var; };

  Moments moments( const NCV::VDOSGn& gn, unsigned n )
  {
    //Trapezoidal moments of the raw spectrum of Gn:
    const NCV::VDOSGn::Order order( n );
    const auto& s = gn.getRawSpectrum( order );
    const auto r = gn.eRange( order );
    const double d = ( r.second - r.first ) / double( s.size() - 1 );
    NC::StableSum s0, s1, s2;
    for ( auto i : NC::ncrange( s.size() ) ) {
      const double w = ( i == 0 || i + 1 == s.size() ? 0.5 : 1.0 ) * s[i] * d;
      const double e = r.first + double(i) * d;
      s0.add( w );
      s1.add( w * e );
      s2.add( w * e * e );
    }
    const double norm = s0.sum();
    const double mean = s1.sum() / norm;
    return { norm, mean, s2.sum() / norm - mean * mean };
  }

  NC::VDOSData finelyBinnedVDOS( double temperature )
  {
    //Many bins, broad bands, narrow peaks and bin-to-bin roughness, similar to
    //VDOS curves from MD simulations. Expanding such curves involves convolving
    //orders of different binwidths:
    auto g = []( double x, double c, double w )
    {
      return std::exp( -NC::ncsquare( ( x - c ) / w ) );
    };
    NC::RandXRSRImpl rng( 12345 );
    NC::VectD egrid, dens;
    const unsigned n = 9000;
    for ( auto i : NC::ncrange( 1u, n + 1 ) ) {
      const double e = 0.38 * double(i) / n;
      egrid.push_back( e );
      //Bin-to-bin roughness, like statistical noise:
      const double rough = 0.8 + 0.4 * rng.generate();
      dens.push_back( rough * ( e * std::exp( -e / 0.02 ) / 0.02
                                + 0.3 * g( e, 0.05, 0.003 )
                                + 0.5 * g( e, 0.2, 0.01 )
                                + 0.4 * g( e, 0.36, 0.005 ) ) );
    }
    dens.back() = 0.0;//standard input ends with a zero
    auto reg = NCV::regulariseVDOSGrid( egrid, dens );
    return NC::VDOSData( NC::PairDD( reg.first.front(), reg.first.back() ),
                         std::move( reg.second ),
                         NC::Temperature{ temperature },
                         NC::SigmaBound{ 7.6 }, NC::AtomMass{ 2.014 } );
  }

  void checkMoments( double temperature, double maxrelerr )
  {
    //Gn is the n-fold self-convolution of G1, so its norm is that of G1 to
    //the power n, and its mean and variance are n times those of G1:
    const auto vdosdata = finelyBinnedVDOS( temperature );
    NCV::VDOSEval ve( vdosdata );
    NCV::VDOSGn gn( ve );
    const unsigned nmax = 60;
    gn.growMaxOrder( nmax );
    const auto m1 = moments( gn, 1 );
    double worst_norm( 0.0 ), worst_mean( 0.0 ), worst_var( 0.0 );
    for ( auto n : NC::ncrange( 2u, nmax + 1 ) ) {
      const auto m = moments( gn, n );
      auto upd = []( double& worst, double ratio )
      {
        worst = NC::ncmax( worst, NC::ncabs( ratio - 1.0 ) );
      };
      upd( worst_norm, m.norm / std::pow( m1.norm, n ) );
      upd( worst_mean, m.mean / ( n * m1.mean ) );
      upd( worst_var, m.var / ( n * m1.var ) );
    }
    REQUIRE( worst_norm < 1e-10 );
    REQUIRE( worst_mean < maxrelerr );
    REQUIRE( worst_var < maxrelerr );
    std::cout << "T=" << temperature << "K: norm, mean and variance of G2..G"
              << nmax << " OK" << std::endl;
  }
}

int main()
{
  //Not exact, as orders are thinned and truncated. The bounds are somewhat
  //above the errors seen, and far below those seen when an order is coarsened
  //for a convolution by keeping every n'th point:
  checkMoments( 20.0, 1.5e-3 );
  checkMoments( 77.0, 1.5e-2 );
  checkMoments( 293.15, 3e-2 );
  checkMoments( 600.0, 3e-2 );
  return 0;
}
