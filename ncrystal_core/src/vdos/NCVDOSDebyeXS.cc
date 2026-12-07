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

#include "NCrystal/internal/vdos/NCVDOSDebyeXS.hh"
#include "NCrystal/internal/utils/NCMath.hh"
#include "NCrystal/internal/vdos/NCVDOSAniso.hh"
#include "NCrystal/internal/utils/NCGaussLegendre.hh"
#include "NCVDOSDebyeXSData.hh"
#include "NCVDOSDebyeAnisoXSData.hh"

namespace NC = NCrystal;

namespace NCRYSTAL_NAMESPACE {
  namespace {
    namespace D = VDOSDebyeXSData;
    namespace DA = VDOSDebyeAnisoXSData;

    double mapv( double q, double lo, double hi )
    {
      return 2.0 * ( q - lo ) / ( hi - lo ) - 1.0;
    }

    //C2 smoothstep, 0 for t<=0 and 1 for t>=1:
    double smoothStep( double t )
    {
      t = ncmin( 1.0, ncmax( 0.0, t ) );
      return t * t * t * ( 10.0 + t * ( -15.0 + 6.0 * t ) );
    }

    //Legendre polynomials P_0..P_n at t:
    VectD legendreValues( double t, unsigned n )
    {
      VectD p( n + 1 );
      p[0] = 1.0;
      if ( n > 0 )
        p[1] = t;
      for ( unsigned k = 1; k < n; ++k )
        p[k+1] = ( ( 2*k + 1 ) * t * p[k] - k * p[k-1] ) / ( k + 1 );
      return p;
    }

    //sum_i c_i P_i(t), by Clenshaw recurrence:
    double legendreSeries( const VectD& c, double t )
    {
      double b1 = 0.0, b2 = 0.0;
      for ( std::size_t k = c.size(); k-- > 1; ) {
        const double b0 = c[k] + ( 2*k + 1 ) * t * b1 / ( k + 1 ) - ( k + 1 ) * b2 / ( k + 2 );
        b2 = b1;
        b1 = b0;
      }
      return c.front() + t * b1 - 0.5 * b2;
    }

    //Debye-Waller factor per unit alpha: lambda = int_0^x 3/x^3 b coth(b/2) db.
    double debyeLambda( double x )
    {
      auto f = []( double b )
      {
        return b > 1e-8 ? b / std::tanh( 0.5 * b ) : 2.0;
      };
      StableSum s;
      constexpr unsigned n = 16;
      for ( auto i : ncrange( n ) )
        s.add( integrateGaussLegendre8( f, x * i / n, x * ( i + 1 ) / n ) );
      return 3.0 * s.sum() / ( x * x * x );
    }

    //P(2,z) = 1-exp(-z)*(1+z) (regularised lower incomplete gamma):
    double p2( double z )
    {
      if ( z > 0.5 )
        return 1.0 - std::exp( -z ) * ( 1.0 + z );
      //series sum_{k>=2} (-1)^k (k-1) z^k / k!:
      double term = 0.5 * z * z, sum = term;
      for ( unsigned k = 3; k < 20; ++k ) {
        term *= -z / k;
        sum += ( k - 1 ) * term;
      }
      return sum;
    }

    //P(2,zp)-P(2,zm), zm<=zp:
    double p2diff( double zm, double zp )
    {
      if ( zm > 2.0 )
        return std::exp( -zm ) * ( 1.0 + zm ) - std::exp( -zp ) * ( 1.0 + zp );
      return p2( zp ) - p2( zm );
    }
  }
}

std::pair<NC::AtomMass,NC::AtomMass> NC::VDOS::VDOSDebyeXS::massRange()
{
  return { AtomMass{ D::Amin / const_inv_neutron_mass_amu },
           AtomMass{ D::Amax / const_inv_neutron_mass_amu } };
}

double NC::VDOS::VDOSDebyeXS::maxTOverTDebye()
{
  return 1.0 / D::xlow;
}

NC::VDOS::VDOSDebyeXS::VDOSDebyeXS( DebyeTemperature td,
                                    Temperature temp,
                                    AtomMass mass )
{
  td.validate();
  temp.validate();
  mass.validate();
  m_x = td.dbl() / temp.dbl();
  m_A = mass.dbl() * const_inv_neutron_mass_amu;
  if ( !( m_x >= D::xlow ) )
    NCRYSTAL_THROW2( CalcError, "Debye model cross sections are not supported"
                     " for T/TDebye="<<fmt(1.0/m_x)<<" (must be at most "
                     <<fmt(1.0/D::xlow)<<")." );
  if ( !( m_A >= D::Amin && m_A <= D::Amax ) )
    NCRYSTAL_THROW2( CalcError, "Debye model cross sections are not supported"
                     " for atomic mass "<<mass<<"." );
  m_kT = constant_boltzmann * temp.dbl();
  m_ktheta = constant_boltzmann * td.dbl();
  m_lam = debyeLambda( m_x );
  m_sigfree = ncsquare( m_A / ( m_A + 1.0 ) );

  //Fitted multi-phonon part: weights and u-series for fixed x and A (the fit
  //is constant to O(1/x^2) beyond xmax, the cold limit). The pieces for
  //x<xmin blend with those above over [xcblend_lo,xmin]:
  static_assert( sizeof(D::pieces) / sizeof(D::pieces[0]) == 6, "" );
  m_umax = D::umax * ncmax( 1.0, D::xcblend_lo / m_x );
  const double xc = ncmin( m_x, D::xmax );
  const double sx = smoothStep( std::log( xc / D::xblend_lo )
                                / std::log( D::xblend_hi / D::xblend_lo ) );
  const double sc = smoothStep( std::log( xc / D::xcblend_lo )
                                / std::log( D::xmin / D::xcblend_lo ) );
  const double ta = mapv( std::log( m_A + 1.0 ), std::log( D::Amin + 1.0 ),
                          std::log( D::Amax + 1.0 ) );
  for ( auto ip : ncrange( 6 ) ) {
    const auto& p = D::pieces[ip];
    auto& ser = m_series[ip];
    ser.wx = ( p.xlo == D::xlow
               ? 1.0 - sc
               : ( p.xlo == D::xcblend_lo ? sc * ( 1.0 - sx ) : sx ) );
    if ( !( ser.wx > 0.0 ) )
      continue;
    const auto lx = legendreValues( mapv( std::log( xc ), std::log( p.xlo ),
                                          std::log( p.xhi ) ), p.dx );
    const auto la = legendreValues( ta, p.da );
    ser.c.assign( p.du + 1, 0.0 );
    const double * c = &D::coefs[p.offset];
    for ( auto i : ncrange( p.du + 1 ) ) {
      double si = 0.0;
      for ( auto j : ncrange( p.dx + 1 ) )
        for ( auto k : ncrange( p.da + 1 ) )
          si += *c++ * lx[j] * la[k];
      ser.c[i] = si;
    }
  }
  m_sigUmax = sigma1( m_umax * m_ktheta / m_kT ) + sigmaMP( m_umax );
}

namespace NCRYSTAL_NAMESPACE {
  namespace {
    //Integral over s=sqrt(e+b) of f(s) for b in [max(-x,-e),x] (split at
    //b=0, i.e. at the energy loss/gain boundary), with breakpoints at b = 0,
    //+-x*2^-k, down to the smallest feature scale: the exp(-b) fall-off
    //(width ~1) and the alpha band near b=0, where lam*alpha- is O(1) for
    //|b| ~ 2*sqrt(e*A/lam), lamA being lam/A:
    template <class Func>
    double integrateOnePhonon( const Func& f, double e, double x, double lamA )
    {
      const double blo = -ncmin( x, e );
      const double bmin = ncmin( 0.5, 2.0 * std::sqrt( e / lamA ) + 1e-300 );
      const int kmax = ncmin( 20, ncmax( 2, static_cast<int>( std::ceil( std::log2( x / bmin ) ) ) ) );
      //Energy gain beyond b=40 is negligible (exp(-40) relative):
      const double bhi = ncmin( x, 40.0 );
      VectD bpts = { blo, 0.0, bhi };
      for ( int k = 1; k <= kmax; ++k ) {
        const double b = std::ldexp( x, -k );
        if ( b < bhi )
          bpts.push_back( b );
        if ( -b > blo )
          bpts.push_back( -b );
      }
      std::sort( bpts.begin(), bpts.end() );
      StableSum s;
      double sprev = std::sqrt( ncmax( 0.0, e + bpts.front() ) );
      for ( auto it = std::next( bpts.begin() ); it != bpts.end(); ++it ) {
        const double snext = std::sqrt( e + *it );
        s.add( integrateGaussLegendre8( f, sprev, snext ) );
        sprev = snext;
      }
      return s.sum();
    }
  }
}

double NC::VDOS::VDOSDebyeXS::sigma1( double e ) const
{
  //One-phonon part, e=E/kT: A/(4e) int_{max(-x,-e)}^x G1(b) W1(b) db with
  //G1(b) = 3/(x^3 lam) b/(exp(b)-1), lam*W1 = P(2,lam*alpha+)-P(2,lam*alpha-)
  //and alpha+- = (sqrt(e)+-sqrt(e+b))^2/A, integrated in s=sqrt(e+b):
  const double se = std::sqrt( e );
  const double lamA = m_lam / m_A;
  auto f = [se,e,lamA]( double s )
  {
    const double b = s * s - e;
    const double g = ncabs( b ) > 1e-12 ? b / std::expm1( b ) : 1.0 - 0.5 * b;
    return 2.0 * s * g * p2diff( lamA * ncsquare( se - s ), lamA * ncsquare( se + s ) );
  };
  return m_A / ( 4.0 * e ) * 3.0 / ( m_x * m_x * m_x * m_lam * m_lam )
    * integrateOnePhonon( f, e, m_x, lamA );
}

double NC::VDOS::VDOSDebyeXS::sigma1Terms( double e ) const
{
  //As sigma1, but for exp(-lam*alpha) replaced by a sum of terms
  //c_k*exp(-W_k*alpha), each giving
  //c_k/W_k^2*(P(2,W_k*alpha+)-P(2,W_k*alpha-)):
  const double se = std::sqrt( e );
  const auto& dw = m_dw;
  auto f = [se,e,&dw]( double s )
  {
    const double b = s * s - e;
    const double g = ncabs( b ) > 1e-12 ? b / std::expm1( b ) : 1.0 - 0.5 * b;
    const double am = ncsquare( se - s ), ap = ncsquare( se + s );
    double v = 0.0;
    for ( auto& t : dw )
      v += t.first * p2diff( t.second * am, t.second * ap );
    return 2.0 * s * g * v;
  };
  double lamAmax = 0.0;
  for ( auto& t : dw )
    lamAmax = ncmax( lamAmax, t.second );
  return m_A / ( 4.0 * e ) * 3.0 / ( m_x * m_x * m_x )
    * integrateOnePhonon( f, e, m_x, lamAmax );
}

double NC::VDOS::VDOSDebyeXS::sigmaMP( double u ) const
{
  //Blend of the fitted pieces, giving log(sigma_ge2/sigma_free), for
  //0<u<=m_umax (the sqrt(u) pieces start at u=0):
  const double su = smoothStep( std::log( u / D::ublend_lo )
                                / std::log( D::ublend_hi / D::ublend_lo ) );
  nc_assert( u <= m_umax * ( 1.0 + 1e-12 ) );
  double y = 0.0;
  for ( auto ip : ncrange( 6 ) ) {
    const auto& p = D::pieces[ip];
    const auto& ser = m_series[ip];
    const double w = ser.wx * ( p.sqrtu ? 1.0 - su : su );
    if ( !( w > 0.0 ) )
      continue;
    if ( p.sqrtu ) {
      y += w * ( legendreSeries( ser.c, mapv( std::sqrt( u ), 0.0, std::sqrt( p.uhi ) ) )
                 - 0.5 * std::log( u ) );
    } else {
      y += w * legendreSeries( ser.c, mapv( std::log( u ), std::log( p.ulo ),
                                            std::log( p.uhi ) ) );
    }
  }
  return m_sigfree * std::exp( y );
}

double NC::VDOS::VDOSDebyeXS::sigmaShapeCorr( double u ) const
{
  //-sigma_free/sqrt(u) times the weighted blend of the fitted pieces for u
  //in [ulow,umax], falling like 1/sqrt(u) below (as in the 1/v regime) and
  //like 1/u above:
  const double uu = ncclamp( u, DA::ulow, DA::umax );
  const double su = smoothStep( std::log( uu / DA::ublend_lo )
                                / std::log( DA::ublend_hi / DA::ublend_lo ) );
  double y = 0.0;
  for ( auto ip : ncrange( 4 ) ) {
    const auto& p = DA::pieces[ip];
    const auto& ser = m_series[ip];
    const double w = ser.wx * ( p.sqrtu ? 1.0 - su : su );
    if ( !( w > 0.0 ) )
      continue;
    y += w * legendreSeries( ser.c, p.sqrtu
                             ? mapv( std::sqrt( uu ), 0.0,
                                     std::sqrt( DA::ublend_hi ) )
                             : mapv( std::log( uu ), std::log( DA::ublend_lo ),
                                     std::log( DA::ufit ) ) );
  }
  return -m_sigfree * y * ( u < uu ? 1.0 / std::sqrt( u )
                            : std::sqrt( uu ) / u );
}

NC::PairDD NC::VDOS::VDOSDebyeXS::sigmaParts( NeutronEnergy ekin ) const
{
  if ( !( ekin.dbl() > 0.0 ) )
    return { 0.0, 0.0 };
  if ( m_mode == Mode::ShapeCorrection )
    return { 0.0, sigmaShapeCorr( ekin.dbl() / m_ktheta ) };
  if ( m_mode == Mode::OnePhonon )
    return { sigma1Terms( ekin.dbl() / m_kT ), 0.0 };
  const double u = ekin.dbl() / m_ktheta;
  if ( m_mode == Mode::MultiPhonon && u <= m_umax )
    return { 0.0, sigmaMP( u ) };
  const double s1 = sigma1( ekin.dbl() / m_kT );
  //Above umax the total approaches the exact limit as sigma_free + c/E, with
  //c matching at umax:
  const double smp = ( u <= m_umax ? sigmaMP( u )
                       : ( m_sigfree + ( m_sigUmax - m_sigfree )
                           * ( m_umax / u ) - s1 ) );
  if ( m_mode == Mode::MultiPhonon )
    return { 0.0, smp };
  return { s1, smp };
}

NC::VDOS::VDOSDebyeXS::VDOSDebyeXS( MultiPhononOnly_t, DebyeTemperature td,
                                    Temperature temp, AtomMass mass )
  : VDOSDebyeXS( td, temp, mass )
{
  m_mode = Mode::MultiPhonon;
}

NC::VDOS::VDOSDebyeXS::VDOSDebyeXS( OnePhononOnly_t, DebyeTemperature td,
                                    Temperature temp, AtomMass mass,
                                    DebyeTemperature dwRef,
                                    Span<const PairDD> dwTerms )
  : VDOSDebyeXS( td, temp, mass )
{
  dwRef.validate();
  nc_assert_always( !dwTerms.empty() );
  m_mode = Mode::OnePhonon;
  const double wref = debyeLambda( dwRef.dbl() / temp.dbl() );
  m_dw.reserve( dwTerms.size() );
  for ( auto& t : dwTerms ) {
    nc_assert_always( t.first >= 0.0 && t.second > 0.0 );
    const double w = t.second * wref;
    m_dw.emplace_back( t.first / ( w * w ), w / m_A );
  }
}

NC::VDOS::VDOSDebyeXS::VDOSDebyeXS( ShapeCorrection_t, DebyeTemperature td,
                                    Temperature temp, AtomMass mass,
                                    PairDD weights )
  : VDOSDebyeXS( td, temp, mass )
{
  nc_assert_always( weights.first >= 0.0 && weights.second >= 0.0 );
  m_mode = Mode::ShapeCorrection;
  m_umax = DA::umax;
  //Fitted in X=T/TDebye and A: constant in X below Xmin (the cold limit),
  //faded out over [Xfade,Xmax] (negligible there), constant in A below Amin:
  static_assert( sizeof(DA::pieces) / sizeof(DA::pieces[0]) == 4, "" );
  const double X = 1.0 / m_x;
  const double fade = 1.0 - smoothStep( std::log( X / DA::Xfade )
                                        / std::log( DA::Xmax / DA::Xfade ) );
  const double tx = mapv( std::log( ncclamp( X, DA::Xmin, DA::Xmax ) ),
                          std::log( DA::Xmin ), std::log( DA::Xmax ) );
  const double ta = mapv( std::log( ncmax( m_A, DA::Amin ) + 1.0 ),
                          std::log( DA::Amin + 1.0 ),
                          std::log( DA::Amax + 1.0 ) );
  for ( auto& ser : m_series ) {
    ser.wx = 0.0;
    ser.c.clear();
  }
  for ( auto ip : ncrange( 4 ) ) {
    const auto& p = DA::pieces[ip];
    auto& ser = m_series[ip];
    ser.wx = fade * ( p.shape == 0 ? weights.first : weights.second );
    const auto lx = legendreValues( tx, p.dx );
    const auto la = legendreValues( ta, p.da );
    ser.c.assign( p.du + 1, 0.0 );
    //Only terms with i/du+j/dx+k/da <= cut10/10 are stored:
    const unsigned lim = p.cut10 * p.du * p.dx * p.da;
    const double * c = &DA::coefs[p.offset];
    for ( unsigned i = 0; i <= p.du; ++i )
      for ( unsigned j = 0; j <= p.dx; ++j )
        for ( unsigned k = 0; k <= p.da; ++k )
          if ( 10 * ( i * p.dx * p.da + j * p.du * p.da + k * p.du * p.dx )
               <= lim )
            ser.c[i] += *c++ * lx[j] * la[k];
    nc_assert( c <= &DA::coefs[0] + DA::ncoefs );
  }
}

NC::PairDD
NC::VDOS::VDOSDebyeXS::calcShapeCorrectionWeights
( const DisplacementShapes& shapes )
{
  StableSum wtot, w1, w2;
  for ( const auto& e : shapes.entries() ) {
    const auto& l = e.l;
    const double s = ( ncsquare( l[0] - l[1] ) + ncsquare( l[0] - l[2] )
                       + ncsquare( l[1] - l[2] ) ) / 15.0;
    double d2 = 0.0, d3 = 0.0;
    for ( auto li : l ) {
      const double d = li - 1.0;
      d2 += d * d;
      d3 += d * d * d;
    }
    const double q = ( d2 > 0.0 ? ncclamp( std::sqrt( 6.0 ) * d3
                                           / ( d2 * std::sqrt( d2 ) ),
                                           -1.0, 1.0 ) : 0.0 );
    wtot.add( e.weight );
    w1.add( e.weight * s * 0.5 * ( 1.0 + q ) );
    w2.add( e.weight * s * 0.5 * ( 1.0 - q ) );
  }
  return { w1.sum() / wtot.sum(), w2.sum() / wtot.sum() };
}

double NC::VDOS::VDOSDebyeXS::calcShapeCorrectionGain( DebyeTemperature td,
                                                       Temperature temp,
                                                       AtomMass mass,
                                                       PairDD weights )
{
  td.validate();
  temp.validate();
  mass.validate();
  const double X = temp.dbl() / td.dbl();
  if ( !( X < DA::Xmax ) )
    return 0.0;//no correction
  //Bilinear in log(A+1) and log(X), constant beyond the grid:
  auto locate = []( const double * g, unsigned n, double v, double offset )
  {
    //index i and fraction f of the cell [g[i],g[i+1]] holding v
    unsigned i = 0;
    while ( i + 2 < n && v > g[i+1] )
      ++i;
    const double lo = std::log( g[i] + offset );
    const double hi = std::log( g[i+1] + offset );
    return std::pair<unsigned,double>
      ( i, ncclamp( ( std::log( v + offset ) - lo ) / ( hi - lo ), 0.0, 1.0 ) );
  };
  const auto ia = locate( DA::gainA, DA::ngainA,
                          mass.dbl() * const_inv_neutron_mass_amu, 1.0 );
  const auto ix = locate( DA::gainX, DA::ngainX, X, 0.0 );
  double res = 0.0;
  for ( unsigned ishape = 0; ishape < 2; ++ishape ) {
    const auto& g = DA::gain[ishape];
    const double lo = g[ia.first][ix.first]
      + ix.second * ( g[ia.first][ix.first+1] - g[ia.first][ix.first] );
    const double hi = g[ia.first+1][ix.first]
      + ix.second * ( g[ia.first+1][ix.first+1] - g[ia.first+1][ix.first] );
    res += ( ishape == 0 ? weights.first : weights.second )
      * ( lo + ia.second * ( hi - lo ) );
  }
  return res;
}

double NC::VDOS::VDOSDebyeXS::sigma( NeutronEnergy ekin ) const
{
  auto p = sigmaParts( ekin );
  return p.first + p.second;
}

NC::IsoXSTable NC::VDOS::VDOSDebyeXS::createXSTabulation() const
{
  //Cubic Hermite pieces of g=sqrt(E)*sigma (the q coefficients of the table),
  //nodes log-spaced in u=E/(k theta) from E<=1e-4*kT (deep in the 1/v
  //regime) to umax (40 per decade from min(0.05,0.1/x) to 30, fewer
  //where sigma is smooth), plus u=1 and nodes crowding towards it from
  //both sides (the one-phonon part starts like (u-1)^1.5 there), with
  //three-point slopes (one-sided at u=1 and the ends). Tails: t0/sqrt(E)+t1
  //below (matching value and slope), and above the same sigma_free+c/E form
  //as used by sigma(..):
  const double ulo = ncmin( 1e-5, 1e-4 / m_x );
  auto logspaced = []( double a, double b, double perdecade )
  {
    return geomspace( a, b, static_cast<unsigned>( std::ceil( perdecade * std::log10( b / a ) ) ) + 1 );
  };
  const double udense = ncmin( 0.05, 0.1 / m_x );//below: E < 0.1 kT, smooth
  VectD us = logspaced( ulo, udense, 12.0 );
  for ( auto v : logspaced( udense, 30.0, 40.0 ) )
    us.push_back( v );
  if ( m_umax > 30.0 )
    for ( auto v : logspaced( 30.0, m_umax, 16.0 ) )
      us.push_back( v );
  us.push_back( 1.0 );
  for ( int k = 1; k <= 12; ++k ) {
    us.push_back( 1.0 + std::ldexp( 0.4, -k ) );
    us.push_back( 1.0 - std::ldexp( 0.4, -k ) );
  }
  std::sort( us.begin(), us.end() );
  us.erase( std::unique( us.begin(), us.end() ), us.end() );
  const std::size_t n = us.size();
  const std::size_t ikink = std::lower_bound( us.begin(), us.end(), 1.0 ) - us.begin();
  VectD E( n ), g( n );
  for ( auto i : ncrange( n ) ) {
    E[i] = us[i] * m_ktheta;
    g[i] = std::sqrt( E[i] ) * sigma( NeutronEnergy{ E[i] } );
  }
  //Slope at node i from nodes a<b<c (one of which is i):
  auto slope = [&E,&g]( std::size_t i, std::size_t a, std::size_t b, std::size_t c )
  {
    const double h1 = E[b] - E[a], h2 = E[c] - E[b];
    const double d1 = ( g[b] - g[a] ) / h1, d2 = ( g[c] - g[b] ) / h2;
    if ( i == a )
      return d1 - h1 * ( d2 - d1 ) / ( h1 + h2 );
    if ( i == c )
      return d2 + h2 * ( d2 - d1 ) / ( h1 + h2 );
    return ( h1 * d2 + h2 * d1 ) / ( h1 + h2 );
  };
  auto slopeFrom = [&slope,n]( std::size_t i, bool rightside )
  {
    //Neighbours on one side of the kink (or of the ends) only:
    if ( rightside || i == 0 )
      return slope( i, i, i + 1, i + 2 );
    if ( i + 1 == n )
      return slope( i, i - 2, i - 1, i );
    return slope( i, i - 1, i, i + 1 );
  };
  IsoXSTable res;
  res.E = E;
  res.q.reserve( 4 * ( n - 1 ) );
  for ( auto i : ncrange( n - 1 ) ) {
    const double h = E[i+1] - E[i];
    const double s0 = ( i == ikink ? slopeFrom( i, true ) : slopeFrom( i, false ) );
    const double s1 = ( i + 1 == ikink ? slope( i + 1, i - 1, i, i + 1 ) : slopeFrom( i + 1, false ) );
    const double d0 = h * s0, d1 = h * s1;
    res.q.insert( res.q.end(), { g[i], d0, 3.0 * ( g[i+1] - g[i] ) - 2.0 * d0 - d1,
                                 2.0 * ( g[i] - g[i+1] ) + d0 + d1 } );
  }
  //Below the grid: g = t0 + t1*sqrt(E), matching g and dg/dE at E[0]:
  const double se0 = std::sqrt( E.front() );
  res.tail[1] = 2.0 * se0 * slopeFrom( 0, true );
  res.tail[0] = g.front() - res.tail[1] * se0;
  //Above the grid: the same form as used by sigma(..):
  if ( m_mode == Mode::ShapeCorrection ) {
    res.tail[2] = sigmaShapeCorr( m_umax ) * m_umax * m_ktheta;
  } else if ( m_mode == Mode::Total ) {
    res.tail[3] = m_sigfree;
    res.tail[2] = ( m_sigUmax - m_sigfree ) * m_umax * m_ktheta;
  } else {
    //The one-phonon part falls like c/E, the multi-phonon part is the rest:
    const double emax = m_umax * m_ktheta;
    const double s1 = ( m_mode == Mode::OnePhonon ? sigma1Terms( emax / m_kT )
                        : sigma1( emax / m_kT ) );
    const bool one = ( m_mode == Mode::OnePhonon );
    res.tail[3] = one ? 0.0 : m_sigfree;
    res.tail[2] = ( one ? s1 : m_sigUmax - m_sigfree - s1 ) * emax;
  }
  return res;
}
