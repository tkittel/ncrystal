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


#include "NCrystal/internal/vdos/NCVDOSDebyeSglPhSampler.hh"
#include "NCrystal/internal/vdos/NCVDOSDebyeXS.hh"
#include "NCrystal/internal/phys_utils/NCKinUtils.hh"
#include "NCrystal/internal/utils/NCGaussLegendre.hh"
#include "NCrystal/internal/utils/NCMath.hh"
#include "NCrystal/interfaces/NCRNG.hh"
#include <iostream>

namespace NC = NCrystal;
namespace NCV = NCrystal::VDOS;

#define REQUIRE(x) nc_assert_always(x)

namespace {

  //Exact means of beta and alpha (in kT units) of the target density
  //g(beta)*sum_k c_k*alpha*exp(-w_k*alpha), by quadrature:
  NC::PairDD exactMeans( double e, double xD, const std::vector<NC::PairDD>& cw )
  {
    auto g = [xD]( double b )
    {
      const double x = NC::ncabs( b );
      if ( !( x > 0.0 ) || !( x < xD ) )
        return 0.0;
      const double h = x / std::expm1( x );
      return b < 0.0 ? h + x : h;
    };
    auto moments = [&]( double b, unsigned n )
    {
      const auto al = NC::getAlphaLimitsWithDiff( NC::EDivKT{ e }, b );
      double s = 0.0;
      for ( auto& t : cw ) {
        const double w = t.second;
        s += t.first * NC::integrateGaussLegendre( [w,n]( double a )
                                                   { return std::pow( a, double( n ) )
                                                       * std::exp( -w * a ); },
                                                   al.aminus, al.aplus, 24, 4 );
      }
      return g( b ) * s;
    };
    const double lo = -NC::ncmin( e, xD );
    double s0 = 0.0, sb = 0.0, sa = 0.0;
    for ( auto& r : { NC::PairDD{ lo, 0.0 }, NC::PairDD{ 0.0, xD } } ) {
      if ( !( r.second > r.first ) )
        continue;
      s0 += NC::integrateGaussLegendre( [&]( double b ) { return moments( b, 1 ); },
                                        r.first, r.second, 16, 200 );
      sb += NC::integrateGaussLegendre( [&]( double b ) { return b * moments( b, 1 ); },
                                        r.first, r.second, 16, 200 );
      sa += NC::integrateGaussLegendre( [&]( double b ) { return moments( b, 2 ); },
                                        r.first, r.second, 16, 200 );
    }
    return { sb / s0, sa / s0 };
  }
}

int main()
{
  //Sampled means of beta and alpha against exact values, for light and heavy
  //atoms, cold and warm, energies from 10 microeV to 1 eV, with one and with
  //three Debye-Waller terms (weight, ratio to the rate of dwRef):
  auto rng = NC::createBuiltinRNG( 4321 );
  const double kB = NC::constant_boltzmann;
  struct Case { const char * name; double amu, td; };
  const std::vector<Case> cases = { { "H", 1.00794, 1200.0 },
                                    { "C", 12.011, 860.0 },
                                    { "Pb", 207.2, 100.0 } };
  const std::vector<std::vector<NC::PairDD>> termSets
    = { { { 1.0, 1.0 } }, { { 0.5, 0.6 }, { 0.3, 1.2 }, { 0.2, 2.0 } } };
  const unsigned long n = 100000;
  for ( auto& c : cases ) {
    for ( double T : { 20.0, 293.0 } ) {
      for ( auto& terms : termSets ) {
        const NC::DebyeTemperature td{ c.td };
        const NC::Temperature temp{ T };
        const NC::AtomMass mass{ c.amu };
        NCV::VDOSDebyeSglPhSampler sampler( td, temp, mass, td, terms );
        //Rates per unit alpha, as in VDOSDebyeXS:
        const double A = c.amu * NC::const_inv_neutron_mass_amu;
        const double wref = NCV::debyeLambda( c.td / T );
        std::vector<NC::PairDD> cw;
        for ( auto& t : terms )
          cw.emplace_back( t.first, t.second * wref / A );
        for ( double E : { 1e-5, 1e-3, 0.025, 1.0 } ) {
          const double e = E / ( kB * T );
          NC::StableSum sb, sb2, sa, sa2;
          for ( unsigned long i = 0; i < n; ++i ) {
            const auto ab = sampler.sampleAlphaBeta( *rng, NC::EDivKT{ e } );
            const auto al = NC::getAlphaLimitsWithDiff( NC::EDivKT{ e }, ab.second );
            REQUIRE( ab.first >= al.aminus && ab.first <= al.aplus );
            sb.add( ab.second );
            sb2.add( ab.second * ab.second );
            sa.add( ab.first );
            sa2.add( ab.first * ab.first );
          }
          const auto ex = exactMeans( e, c.td / T, cw );
          auto pull = [&]( const NC::StableSum& s1, const NC::StableSum& s2,
                           double exact )
          {
            const double m = s1.sum() / n;
            const double var = s2.sum() / n - m * m;
            return ( m - exact ) / std::sqrt( var / n );
          };
          REQUIRE( NC::ncabs( pull( sb, sb2, ex.first ) ) < 5.0 );
          REQUIRE( NC::ncabs( pull( sa, sa2, ex.second ) ) < 5.0 );
        }
        std::cout << c.name << " T=" << T << "K, " << terms.size()
                  << " Debye-Waller term(s): means of beta and alpha within"
                  << " 5 sigma of the exact values at 1e-5, 1e-3, 0.025, 1 eV"
                  << std::endl;
      }
    }
  }
}
