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
#include "NCrystal/internal/utils/NCRandUtils.hh"
#include "NCrystal/internal/utils/NCMath.hh"

namespace NC = NCrystal;

//In units of kT: e=E/kT, x=|beta|, x_D=TDebye/T. The target density in
//(beta,alpha) is g(beta)*sum_k c_k*alpha*exp(-w_k*alpha) on the kinematic
//alpha range, where the Debye one-phonon function g is x/(e^x-1) for energy
//gain (beta>0) and x+x/(e^x-1) for energy loss, for x<x_D. Per term, with
//F(beta) = P(2,w*alpha+)-P(2,w*alpha-) (= w^2 times the alpha integral):
//  (i)  F <= 1,
//  (ii) F <= c*sqrt(e)*exp(-w*alpha-)*sqrt(e')*(e+e'), c=4*w^2, e'=e+beta,
//       using alpha+^2-alpha-^2 = 8*sqrt(e*e')*(e+e').
//For energy loss, e'<=e gives (ii) <= 2c*e^2. For energy gain,
//sqrt(e')*(e+e') <= P+Q*sqrt(x)+R*x^1.5 with P=e^1.5*(1+sqrt(1+1/t)), Q=e,
//R=sqrt(1+t) for any t>0, and alpha- >= (x*(1-1/s)-s*e) for any s>=1 gives
//exp(-w*alpha-) <= exp(w*s*e)*exp(-w*(1-1/s)*x). With x/(e^x-1) <=
//(1+x)*exp(-x), the overlays are mixtures of x^k*exp(-lam*x) (truncated
//Gamma-like) components, with (i) or (ii) used per call whichever has the
//smaller mass. The tuning parameters t and s are kept per node of a grid in
//log(e).

namespace NCRYSTAL_NAMESPACE {
  namespace VDOS {
    namespace {

      //Lower incomplete gamma function gamma(a,m) for a=1,2 and
      //a=1.5,2.5,3.5 (by recurrence from gamma(0.5,m)=sqrt(pi)*erf(sqrt(m))):
      struct IncGammas { double g1, g15, g2, g25, g35; };
      IncGammas incGammas( double m )
      {
        const double em = std::exp( -m ), sm = std::sqrt( m );
        IncGammas r;
        r.g1 = -std::expm1( -m );
        r.g2 = 1.0 - ( 1.0 + m ) * em;
        const double g05 = std::sqrt( kPi ) * std::erf( sm );
        r.g15 = 0.5 * g05 - sm * em;
        r.g25 = 1.5 * r.g15 - m * sm * em;
        r.g35 = 2.5 * r.g25 - m * m * sm * em;
        return r;
      }

      //Sample x^k*exp(-x) on [0,m] for k in {0,0.5,1,1.5,2.5}:
      double sampleXkExp( RNG& rng, double k, double m )
      {
        if ( m < 1.5 ) {
          //x^k on [0,m], accepted with exp(-x):
          while ( true ) {
            const double x = m * std::pow( rng.generate(), 1.0 / ( k + 1.0 ) );
            if ( rng.generate() < std::exp( -x ) )
              return x;
          }
        }
        //Gamma(k+1) (sums of exponentials, plus z^2/2 for half-integer k),
        //kept if inside:
        const unsigned nexp = static_cast<unsigned>( k + 1.0 );
        const bool half = ( k + 1.0 - nexp ) > 0.25;
        while ( true ) {
          double x = 0.0;
          for ( unsigned i = 0; i < nexp; ++i )
            x -= std::log( rng.generate() );
          if ( half )
            x += 0.5 * ncsquare( randNorm( rng ) );
          if ( x <= m )
            return x;
        }
      }

      //The Debye one-phonon function (without normalisation):
      //Debye one-phonon shape at beta, given emx=exp(-|beta|) (or a negative
      //value if not available). x/(e^x-1)=x*emx/(1-emx) is used for x>0.3,
      //where 1-emx loses at most a few ulps:
      double gDebye( double beta, double xD, double emx )
      {
        const double x = ncabs( beta );
        if ( !( x > 0.0 ) || !( x < xD ) )
          return 0.0;
        const double h = ( emx >= 0.0 && x > 0.3 ? x * emx / ( 1.0 - emx )
                           : x / std::expm1( x ) );
        return beta < 0.0 ? h + x : h;
      }

      constexpr double kLogE0 = -18.420680743952367;//log(1e-8)
      constexpr double kE1 = 2.5;
      constexpr unsigned kNodesPerDecade = 8;
    }
  }
}

NC::VDOS::VDOSDebyeSglPhSampler::VDOSDebyeSglPhSampler( DebyeTemperature td,
                                                        Temperature temp,
                                                        AtomMass mass,
                                                        DebyeTemperature dwRef,
                                                        Span<const PairDD> dwTerms )
  : m_temp( temp )
{
#ifndef NDEBUG
  td.validate();
  temp.validate();
  mass.validate();
  dwRef.validate();
  nc_assert_always( !dwTerms.empty() );
  for ( auto& t : dwTerms )
    nc_assert_always( t.first >= 0.0 && t.second > 0.0 );
#endif
  m_kT = constant_boltzmann * temp.dbl();
  m_xD = td.dbl() / temp.dbl();
  const double A = mass.dbl() * const_inv_neutron_mass_amu;
  const auto mg = incGammas( m_xD );
  m_mg0 = mg.g1;
  m_mg1 = mg.g2;
  m_mg05 = mg.g15;
  m_mg15 = mg.g25;
  m_mg25 = mg.g35;
  m_lnE0 = kLogE0;
  const double dl = std::log( 10.0 ) / kNodesPerDecade;
  m_invDl = 1.0 / dl;
  m_nNodes = static_cast<std::size_t>( std::ceil( ( std::log( kE1 ) - kLogE0 )
                                                  * m_invDl ) ) + 1;
  //Rates per unit alpha as in VDOSDebyeXS:
  const double wref = debyeLambda( dwRef.dbl() / temp.dbl() );
  m_terms.reserve( dwTerms.size() );
  for ( auto& dt : dwTerms ) {
    if ( !( dt.first > 0.0 ) )
      continue;
    Term term;
    const double wa = dt.second * wref;//per unit alpha times A
    term.rate = wa / A;
    term.weight = dt.first / ( wa * wa );
    term.c = 4.0 * ncsquare( term.rate );
    term.nodes.reserve( m_nNodes );
    const double w = term.rate;
    for ( std::size_t j = 0; j < m_nNodes; ++j ) {
      const double e = std::exp( kLogE0 + j * dl );
      const double s = ncmax( 1.0, std::sqrt( 2.5 / ( e * ( 1.0 + w ) ) ) );
      Node n;
      n.lam = 1.0 + w * ( 1.0 - 1.0 / s );
      n.lamXD = n.lam * m_xD;
      const auto ml = incGammas( n.lamXD );
      const double il1 = 1.0 / n.lam, il15 = il1 / std::sqrt( n.lam );
      n.m0 = ml.g1 * il1;
      n.m1 = ml.g2 * il1 * il1;
      n.m05 = ml.g15 * il15;
      n.m15 = ml.g25 * il15 * il1;
      n.m25 = ml.g35 * il15 * il1 * il1;
      //t minimising the mass of the e^1.5 and x^1.5 terms:
      const double e15 = e * std::sqrt( e );
      const double t = ncclamp( std::pow( ncmax( 1e-300, e15 * ( n.m0 + n.m1 ) )
                                          / ncmax( 1e-300, n.m15 + n.m25 ),
                                          2.0 / 3.0 ), 1e-12, 1e12 );
      n.cP = 1.0 + std::sqrt( 1.0 + 1.0 / t );
      n.cR = std::sqrt( 1.0 + t );
      n.preSlope = w * s;
      term.nodes.push_back( n );
    }
    m_terms.push_back( std::move( term ) );
  }
  nc_assert_always( !m_terms.empty() );
}

NC::PairDD NC::VDOS::VDOSDebyeSglPhSampler::sampleAlphaBeta( RNG& rng,
                                                            EDivKT ediv ) const
{
  const double e = ediv.dbl();
  nc_assert( e > 0.0 );
  const double xD = m_xD;
  //Energy loss is limited to x<=min(x_D,e):
  const double mL = ncmin( xD, e );
  const double emL = std::exp( -mL );
  const double mlx = 0.5 * mL * mL, ml0 = -std::expm1( -mL );
  const double ml1 = 1.0 - ( 1.0 + mL ) * emL;
  //Overlay (i), same for all terms:
  const double wiLossX = mlx, wiLossE = ml0 + ml1, wiGain = m_mg0 + m_mg1;
  const double wi = wiLossX + wiLossE + wiGain;
  const double se = std::sqrt( e ), e15 = e * se, pl = 2.0 * e15;
  const std::size_t inode
    = static_cast<std::size_t>( ncclamp( ( std::log( e ) - m_lnE0 ) * m_invDl
                                         + 0.5, 0.0,
                                         static_cast<double>( m_nNodes - 1 ) ) );
  //Overlay (ii) per term, and the choice:
  struct TermCall {
    const Node* node;
    double k, pre, p, wLossX, wLossE, wG0, wG05, wG15, total;
    bool useI;
  };
  SmallVector<TermCall,4> calls;
  double total = 0.0;
  for ( auto& term : m_terms ) {
    TermCall tc;
    tc.node = &term.nodes[inode];
    const Node& nd = *tc.node;
    tc.k = term.c * se;
    tc.pre = std::exp( nd.preSlope * e );
    tc.p = e15 * nd.cP;
    tc.wLossX = tc.k * pl * mlx;
    tc.wLossE = tc.k * pl * ( ml0 + ml1 );
    tc.wG0 = tc.pre * tc.k * tc.p * ( nd.m0 + nd.m1 );
    tc.wG05 = tc.pre * tc.k * e * ( nd.m05 + nd.m15 );
    tc.wG15 = tc.pre * tc.k * nd.cR * ( nd.m15 + nd.m25 );
    const double wii = tc.wLossX + tc.wLossE + tc.wG0 + tc.wG05 + tc.wG15;
    tc.useI = ( wi <= wii );
    tc.total = term.weight * ( tc.useI ? wi : wii );
    total += tc.total;
    calls.push_back( tc );
  }
  while ( true ) {
    //Pick a term by its overlay mass (again after each rejection):
    std::size_t it = 0;
    {
      double r = rng.generate() * total;
      while ( it + 1 < calls.size() && ( r -= calls[it].total ) >= 0.0 )
        ++it;
    }
    const auto& tc = calls[it];
    const auto& term = m_terms[it];
    const Node& nd = *tc.node;
    double beta, env, emx = -1.0;
    if ( tc.useI ) {
      double r = rng.generate() * wi;
      if ( r < wiLossX ) {
        beta = -mL * std::sqrt( rng.generate() );
      } else if ( ( r -= wiLossX ) < wiLossE ) {
        beta = -( rng.generate() * wiLossE < ml0 ? sampleXkExp( rng, 0.0, mL )
                  : sampleXkExp( rng, 1.0, mL ) );
      } else {
        beta = ( rng.generate() * wiGain < m_mg0 ? sampleXkExp( rng, 0.0, xD )
                 : sampleXkExp( rng, 1.0, xD ) );
      }
      const double x = ncabs( beta );
      emx = std::exp( -x );
      env = ( 1.0 + x ) * emx + ( beta < 0.0 ? x : 0.0 );
    } else {
      double r = rng.generate() * ( tc.wLossX + tc.wLossE + tc.wG0 + tc.wG05
                                    + tc.wG15 );
      double x;
      if ( r < tc.wLossX ) {
        x = mL * std::sqrt( rng.generate() );
        beta = -x;
        emx = std::exp( -x );
        env = tc.k * pl * ( x + ( 1.0 + x ) * emx );
      } else if ( ( r -= tc.wLossX ) < tc.wLossE ) {
        x = ( rng.generate() * ( ml0 + ml1 ) < ml0 ? sampleXkExp( rng, 0.0, mL )
              : sampleXkExp( rng, 1.0, mL ) );
        beta = -x;
        emx = std::exp( -x );
        env = tc.k * pl * ( x + ( 1.0 + x ) * emx );
      } else {
        r -= tc.wLossE;
        const double lxd = nd.lamXD;
        double y;
        if ( r < tc.wG0 )
          y = ( rng.generate() * ( nd.m0 + nd.m1 ) < nd.m0
                ? sampleXkExp( rng, 0.0, lxd ) : sampleXkExp( rng, 1.0, lxd ) );
        else if ( ( r -= tc.wG0 ) < tc.wG05 )
          y = ( rng.generate() * ( nd.m05 + nd.m15 ) < nd.m05
                ? sampleXkExp( rng, 0.5, lxd ) : sampleXkExp( rng, 1.5, lxd ) );
        else
          y = ( rng.generate() * ( nd.m15 + nd.m25 ) < nd.m15
                ? sampleXkExp( rng, 1.5, lxd ) : sampleXkExp( rng, 2.5, lxd ) );
        x = y / nd.lam;
        beta = x;
        env = ( tc.pre * tc.k * ( 1.0 + x ) * std::exp( -nd.lam * x )
                * ( tc.p + e * std::sqrt( x ) + nd.cR * x * std::sqrt( x ) ) );
      }
    }
    const double g = gDebye( beta, xD, emx );
    if ( !( g > 0.0 ) || !( beta > -e ) )
      continue;
    const auto al = getAlphaLimitsWithDiff( ediv, beta );
    const double w = term.rate;
    //Accept if v<g*F with F=P2(zp)-P2(zm)=int_zm^zp z*exp(-z)dz, first
    //against bounds from 1-z<=exp(-z)<=1 (and F<=1), without exp:
    const double v = rng.generate() * env;
    const double zm = w * al.aminus, zp = w * al.aplus, dz = w * al.adiff;
    const double fup = 0.5 * dz * ( zp + zm );
    if ( !( v < g * ncmin( 1.0, fup ) ) )
      continue;
    const double flow = fup - dz * ( zp * zp + zp * zm + zm * zm ) / 3.0;
    if ( !( v < g * flow ) && !( v < g * p2diff( zm, zp ) ) )
      continue;
    //Exact alpha from alpha*exp(-w*alpha) on [alpha-,alpha+]:
    const double alpha = randXExpMinusX( rng, w * al.aminus, w * al.aplus ) / w;
    return { alpha, beta };
  }
}

NC::ScatterOutcomeIsotropic
NC::VDOS::VDOSDebyeSglPhSampler::sampleScatter( RNG& rng,
                                                NeutronEnergy ekin ) const
{
  const auto ab = sampleAlphaBeta( rng, EDivKT{ ekin.dbl() / m_kT } );
  const auto r = convertABToDeltaEMuWithIsotropicFallback( ab.first, ab.second,
                                                          ekin, m_kT, rng );
  return { NeutronEnergy{ ekin.dbl() + r.deltaE }, CosineScatAngle{ r.mu } };
}
