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

#include "NCAtomCurvesCalc.hh"
#include "NCrystal/internal/utils/NCIter.hh"
#include <numeric>

// Fast calculation of the curves of an element or isotope. All its curves are
// linear sums over the same resonances: absorption*sqrt(E), Re(b), Im(b), and
// also all scattering. For the latter, a resonance with P=1/(p-E) and p=E0-i*W,
// and strength r in the scattering length b_J(E) of a spin state, gets the
// coefficient 2*r*conj(b_J(conj(p))). All that is left is smooth. The energy
// range is split into windows. In each window, the sum over all resonances
// which are not close to it is a polynomial, and only those which are close are
// evaluated one by one. Windows are made by halving larger ones, where each
// half gets the polynomial of the larger one, plus the resonances which were
// close to that but are not close to the half.

namespace NC = NCrystal;
namespace NCAC = NCrystal::AtomCurves;

namespace NCRYSTAL_NAMESPACE {
  namespace AtomCurves {
    namespace {

      //The first is averaged over atoms, and the others over collisions:
      enum : unsigned { jAbs, jRe, jIm, jScat };
      constexpr unsigned nSums = 4;

      class ResonanceSums final {
      public:
        ResonanceSums( const DefinitionData&, Temperature );

        //All sums, and upper bounds of their fourth derivatives:
        struct Result { Sums sums; double d4[nSums]; };
        void eval( double ekin, Result& ) const;

        struct Term {
          double ekin, hw;//E0 and W
          double sr, si;//sqrt(E0-i*W)
          double a, ia;//thermal energy, and one over its square root
          double c[nSums][2];//c[0]*Re(P)+c[1]*Im(P)
          double r[2];//strength in the scattering length*sqrt(4*pi*weight)
          unsigned inuc, group;//nuclide, and nuclide with spin state
        };
        const std::vector<Term>& terms() const { return m_terms; }

        //Energies where the smooth part changes too much for one cubic:
        VectD smoothEnergies() const;

      private:
        static constexpr unsigned npoly = 10;
        struct Window {
          double lo, hi;
          std::size_t near0, near1;//range in m_near
          double far[npoly][nSums];//coefficients of Chebyshev polynomials
          double d4[nSums][2];//upper bounds of fourth derivatives (see split)
        };
        void addSmooth( const Nuclide&, double a );
        void addTerms( const Nuclide&, unsigned inuc, double a,
                       std::vector<Window>& );
        void split( const Window& parent, std::vector<std::size_t>& close,
                    std::size_t begin, unsigned depth );
        static void addFar( const Window&, double ekin, ValDer* );
        template<class TFct>
        static void addPolynomials( Window&, const TFct& );
        static double node( const Window&, unsigned );

        std::vector<Term> m_terms;
        std::vector<std::size_t> m_near;
        std::vector<Window> m_windows;
        VectD m_windowLo;
        VectD m_knots;//energies of the smooth part
        std::vector<ValDer> m_smooth;//nSums per energy
        VectD m_thermal;//of each nuclide
        double m_width = 0.0;//largest Doppler width divided by sqrt(E)
      };

      //Chebyshev polynomials T_n at the nodes cos(pi*(j+0.5)/N): [N*n+j]
      template<unsigned N>
      const std::array<double,N*N>& chebyshevAtNodes()
      {
        static const auto res = []
        {
          std::array<double,N*N> t = {};
          for ( unsigned n = 0; n < N; ++n )
            for ( unsigned j = 0; j < N; ++j )
              t[N*n+j] = std::cos( kPi*n*( j+0.5 )/N );
          return t;
        }();
        return res;
      }
    }
  }
}

double NCAC::ResonanceSums::node( const Window& w, unsigned j )
{
  return ( 0.5*( w.lo+w.hi )
           + 0.5*( w.hi-w.lo )*chebyshevAtNodes<npoly>()[npoly+j] );
}

template<class TFct>
void NCAC::ResonanceSums::addPolynomials( Window& w, const TFct& y )
{
  //Add the polynomials with the values y(j,k) at node j for sum k.
  const auto& t = chebyshevAtNodes<npoly>();
  for ( unsigned n = 0; n < npoly; ++n )
    for ( unsigned k = 0; k < nSums; ++k ) {
      double s = 0.0;
      for ( unsigned j = 0; j < npoly; ++j )
        s += y(j,k)*t[npoly*n+j];
      w.far[n][k] += s*( n ? 2.0 : 1.0 )/npoly;
    }
}

NCAC::ResonanceSums::ResonanceSums( const DefinitionData& def, Temperature temp )
{
  //The first windows are from 0 to 1/4 eV, and then by factors of 2:
  std::vector<Window> tops;
  for ( double lo = 0.0, hi = 0.25; lo < kMaxEkin; lo = hi, hi *= 2.0 ) {
    Window w{};
    w.lo = lo;
    w.hi = ncmin( kMaxEkin, hi );
    tops.push_back( w );
  }
  //Energies for cubics of the smooth part: enough of them, where the third
  //derivative of a spline changes, and halfway between those. Most of the latter
  //are the same.
  for ( int i = -192; i <= 0; i += i < -24 ? 2 : 1 )
    m_knots.push_back( 1.1*kMaxEkin*std::pow( 10.0, i/24.0 ) );
  for ( auto& n : def.nuclides )
    for ( auto& s : n.smooth )
      for ( std::size_t i = 1; i+1 < s.x().size(); ++i ) {
        const double x0 = s.x()[i-1], x1 = s.x()[i];
        m_knots.push_back( ncsquare( x1 ) );
        m_knots.push_back( ncsquare( 0.5*( x0+x1 ) ) );
      }
  std::sort( m_knots.begin(), m_knots.end() );
  m_knots.erase( std::unique( m_knots.begin(), m_knots.end(),
                              []( double a, double b )
                              { return b-a < 1e-5*b; } ), m_knots.end() );
  m_smooth.resize( nSums*m_knots.size() );
  unsigned inuc = 0;
  for ( auto& n : def.nuclides ) {
    const double a = n.thermal( temp );
    m_thermal.push_back( a );
    m_width = ncmax( m_width, 2.0*std::sqrt( a ) );
    addSmooth( n, a );
    addTerms( n, inuc++, a, tops );
  }
  std::sort( m_terms.begin(), m_terms.end(),
             []( const Term& a, const Term& b ) { return a.ekin < b.ekin; } );
  std::vector<std::size_t> all( m_terms.size() );
  std::iota( all.begin(), all.end(), 0 );
  for ( auto& w : tops )
    split( w, all, 0, 0 );
  for ( auto& w : m_windows )
    m_windowLo.push_back( w.lo );
}

void NCAC::ResonanceSums::addSmooth( const Nuclide& n, double a )
{
  ValDer* s = m_smooth.data();
  for ( double e : m_knots ) {
    const double escat = e+2.0*a;
    s[jAbs] += n.fraction*n.evalSmooth( 0, e+a );
    s[jScat] += n.fraction*n.evalSmooth( 1, escat );
    for ( auto i : ncrange( n.nstates ) ) {
      const double w = n.fraction*n.weights[i];
      const auto re = n.evalSmooth( 2+2*i, escat );
      const auto im = n.evalSmooth( 3+2*i, escat );
      s[jRe] += w*re;
      s[jIm] += w*im;
      //Including its change within the thermal motion, as if linear in E with
      //2*a*E the variance of the energy:
      const double linear = 2.0*a*e*( re.d*re.d + im.d*im.d );
      s[jScat] += ( k4Pi*w )*( re*re + im*im + ValDer{ linear, 0.0 } );
    }
    s += nSums;
  }
}

void NCAC::ResonanceSums::addTerms( const Nuclide& n, unsigned inuc, double a,
                                    std::vector<Window>& tops )
{
  if ( n.resonances.empty() )
    return;
  //conj(b_J) without resonances, for the nodes of the first windows at the
  //average energy of the collisions, which is higher by 2*a. The sum is what the
  //resonances add to the polynomials for all scattering.
  struct Node { double ekin, re[2], im[2], sum; };
  std::vector<Node> nodes;
  for ( auto& w : tops )
    for ( unsigned j = 0; j < npoly; ++j ) {
      Node x{};
      x.ekin = node( w, j )+2.0*a;
      for ( auto i : ncrange( n.nstates ) ) {
        x.re[i] = n.evalSmooth( 2+2*i, x.ekin ).v;
        x.im[i] = -n.evalSmooth( 3+2*i, x.ekin ).v;
      }
      nodes.push_back( x );
    }
  for ( auto& r : n.resonances ) {
    Term t{};
    t.ekin = r.ekin;
    t.hw = r.hw;
    const auto s = std::sqrt( Resonance::Cplx( r.ekin, -r.hw ) );
    t.sr = s.real();
    t.si = s.imag();
    t.a = a;
    t.ia = 1.0/std::sqrt( a );
    t.inuc = inuc;
    const double w = n.fraction, br = r.b.real(), bi = r.b.imag();
    t.c[jAbs][0] = w*r.abs[0];
    t.c[jAbs][1] = w*r.abs[1];
    if ( r.state < 0 ) {
      t.c[jScat][0] = w*br;
      t.c[jScat][1] = w*bi;
      m_terms.push_back( t );
      continue;
    }
    const double g = w*n.weights[r.state], g4 = std::sqrt( k4Pi*g );
    t.c[jRe][0] = t.c[jIm][1] = g*br;
    t.c[jRe][1] = -g*bi;
    t.c[jIm][0] = g*bi;
    t.r[0] = g4*br;
    t.r[1] = g4*bi;
    t.group = 2*inuc + r.state;
    //C is conj(b_J) without resonances, continued linearly to conj(p). The
    //coefficient is 2*(bsq+b*C). The rest of the sum over resonances,
    //2*b*(C(E)-C)/(p-E), is smooth and goes into the polynomials.
    const auto sr = n.evalSmooth( 2+2*r.state, r.ekin );
    const auto si = n.evalSmooth( 3+2*r.state, r.ekin );
    const double cr = sr.v - si.d*r.hw, ci = -si.v - sr.d*r.hw;
    const double g8 = 2.0*k4Pi*g;
    t.c[jScat][0] = g8*( r.bsq.real() + br*cr - bi*ci );
    t.c[jScat][1] = -g8*( r.bsq.imag() + br*ci + bi*cr );
    for ( auto& x : nodes ) {
      const double d = r.ekin-x.ekin;
      const double dr = x.re[r.state]-cr, di = x.im[r.state]-ci;
      x.sum += ( g8*( d*( br*dr - bi*di ) - r.hw*( br*di + bi*dr ) )
                 /( d*d + r.hw*r.hw ) );
    }
    m_terms.push_back( t );
  }
  auto it = nodes.begin();
  for ( auto& w : tops ) {
    addPolynomials( w, [it]( unsigned j, unsigned k )
                    { return k==jScat ? std::next( it, j )->sum : 0.0; } );
    it += npoly;
  }
}

void NCAC::ResonanceSums::addFar( const Window& w, double ekin, ValDer* s )
{
  //Clenshaw algorithm, with derivatives.
  const double ih = 2.0/( w.hi-w.lo ), t = ( ekin-0.5*( w.lo+w.hi ) )*ih;
  double b0[nSums] = {}, b1[nSums] = {}, d0[nSums] = {}, d1[nSums] = {};
  for ( unsigned i = npoly-1; i > 0; --i )
    for ( unsigned k = 0; k < nSums; ++k ) {
      const double b = w.far[i][k] + 2.0*t*b0[k] - b1[k];
      const double d = 2.0*b0[k] + 2.0*t*d0[k] - d1[k];
      b1[k] = b0[k];
      b0[k] = b;
      d1[k] = d0[k];
      d0[k] = d;
    }
  for ( unsigned k = 0; k < nSums; ++k )
    s[k] += ValDer{ w.far[0][k] + t*b0[k] - b1[k],
                    ( b0[k] + t*d0[k] - d1[k] )*ih };
}

void NCAC::ResonanceSums::split( const Window& parent,
                                 std::vector<std::size_t>& close,
                                 std::size_t begin, unsigned depth )
{
  //The polynomials of the parent are already those for this range, and those
  //resonances which were close to it are in close, from index begin. Resonances
  //are close if within 2.5 times the half width of the window, and 6 Doppler
  //widths from its edges, or 30 where they are needed for the part which is
  //inelastic at any momentum transfer. The close ones are added at the end of
  //the list. If they are many, the window is halved.
  const std::size_t end = close.size();
  Window win = parent;
  const double c = 0.5*( win.lo+win.hi ), h = 0.5*( win.hi-win.lo );
  const double width = m_width*std::sqrt( win.hi );
  const double far = ncmax( 2.5*h, h + width*( win.lo<kFadeRest[1] ? 30.0 : 6.0 ) );
  double nodes[npoly];
  for ( unsigned j = 0; j < npoly; ++j )
    nodes[j] = node( win, j );
  //For resonances which are not close, the averages of P are
  //P*(1+c0*P+c1*P^2+c2*P^3+c3*P^4), from their expansion in a=kT/A up to a^2.
  struct Expansion { double c[2][4][npoly]; };
  SmallVector<Expansion,10> expansions;
  for ( auto a : m_thermal ) {
    Expansion x;
    for ( unsigned j = 0; j < npoly; ++j ) {
      const double e = nodes[j], f = a*e/( e+0.5*a );
      x.c[0][0][j] = 1.5*a;
      x.c[0][1][j] = a*( 2.0*e + 3.75*a );
      x.c[0][2][j] = 15.0*a*a*e;
      x.c[0][3][j] = 12.0*a*a*e*e;
      x.c[1][0][j] = f*( 2.5 + 0.75*a/e );
      x.c[1][1][j] = f*( 2.0*e + 9.75*a );
      x.c[1][2][j] = 21.0*f*a*e;
      x.c[1][3][j] = 12.0*f*a*e*e;
    }
    expansions.push_back( x );
  }
  double sums[nSums][npoly] = {};
  for ( std::size_t i = begin; i < end; ++i ) {
    const std::size_t iterm = close[i];
    const Term& t = m_terms[iterm];
    const double hw2 = t.hw*t.hw;
    if ( ncsquare( t.ekin-c ) + hw2 < far*far ) {
      close.push_back( iterm );
      continue;
    }
    const auto& x = expansions[t.inuc].c;
    double pr[npoly], pi[npoly], ar[2][npoly], ai[2][npoly];
    for ( unsigned j = 0; j < npoly; ++j ) {
      const double d = t.ekin-nodes[j], in = 1.0/( d*d + hw2 );
      pr[j] = d*in;
      pi[j] = t.hw*in;
    }
    for ( unsigned l = 0; l < 2; ++l )
      for ( unsigned j = 0; j < npoly; ++j ) {
        double re = x[l][3][j], im = 0.0;
        for ( int n = 2; n >= -1; --n ) {
          const double tmp = re*pr[j] - im*pi[j] + ( n>=0 ? x[l][n][j] : 1.0 );
          im = re*pi[j] + im*pr[j];
          re = tmp;
        }
        ar[l][j] = re*pr[j] - im*pi[j];
        ai[l][j] = re*pi[j] + im*pr[j];
      }
    for ( unsigned k = 0; k < nSums; ++k ) {
      const unsigned l = k==jAbs ? 0 : 1;
      for ( unsigned j = 0; j < npoly; ++j )
        sums[k][j] += t.c[k][0]*ar[l][j] + t.c[k][1]*ai[l][j];
    }
  }
  addPolynomials( win, [&sums]( unsigned j, unsigned k )
                  { return sums[k][j]; } );
  if ( close.size()-end > 6 && depth < 14 && h > 2.0*width ) {
    for ( bool upper : { false, true } ) {
      Window half{};
      half.lo = upper ? c : win.lo;
      half.hi = upper ? win.hi : c;
      ValDer v[npoly][nSums];
      for ( unsigned j = 0; j < npoly; ++j )
        addFar( win, node( half, j ), v[j] );
      addPolynomials( half, [&v]( unsigned j, unsigned k )
                      { return v[j][k].v; } );
      split( half, close, end, depth+1 );
    }
  } else {
    win.near0 = m_near.size();
    m_near.insert( m_near.end(), std::next( close.begin(), end ), close.end() );
    win.near1 = m_near.size();
    //The fourth derivative of T_n(t) is largest at the ends of the window, and
    //never above n^2(n^2-1)(n^2-4)(n^2-9)/105*(m+t^2), with these numbers m:
    constexpr double m[npoly] = { 0.0, 0.0, 0.0, 0.0, 1.0,
                                  0.25, 0.12, 0.03, 0.04, 0.01 };
    for ( unsigned n = 4; n < npoly; ++n ) {
      const double n2 = n*n;
      const double f = ( n2*( n2-1.0 )*( n2-4.0 )*( n2-9.0 )
                         /( 105.0*ncsquare( h*h ) ) );
      for ( unsigned k = 0; k < nSums; ++k ) {
        const double x = f*ncabs( win.far[n][k] );
        win.d4[k][0] += m[n]*x;
        win.d4[k][1] += n > 4 ? x : 0.0;
      }
    }
    m_windows.push_back( win );
  }
  close.resize( end );
}

void NCAC::ResonanceSums::eval( double ekin, Result& res ) const
{
  ValDer s[nSums];
  {
    //Smooth part:
    const auto it = std::upper_bound( std::next( m_knots.begin() ),
                                      std::prev( m_knots.end() ), ekin );
    const std::size_t i = std::distance( m_knots.begin(), it )-1;
    const double w = m_knots[i+1]-m_knots[i], iw = 1.0/w;
    const double u = ( ekin-m_knots[i] )*iw;
    const ValDer *a = &m_smooth[nSums*i], *b = a+nSums;
    for ( unsigned k = 0; k < nSums; ++k ) {
      double c[4];
      hermiteCubic( w, a[k], b[k], c );
      s[k] = { evalCubic( c, u ), ( c[1]+u*( 2.0*c[2]+3.0*u*c[3] ) )*iw };
    }
  }
  const auto itw = std::upper_bound( std::next( m_windowLo.begin() ),
                                     m_windowLo.end(), ekin );
  const Window& w = m_windows[std::distance( m_windowLo.begin(), itw )-1];
  addFar( w, ekin, s );
  const double t = ( 2.0*ekin-w.lo-w.hi )/( w.hi-w.lo );
  for ( unsigned k = 0; k < nSums; ++k )
    res.d4[k] = w.d4[k][0] + t*t*w.d4[k][1];

  //Close resonances:
  struct Close { const Term* term; ValDer re, im; };
  SmallVector<Close,16> close;
  const double v = std::sqrt( ekin );
  for ( std::size_t i = w.near0; i < w.near1; ++i ) {
    const Term& r = m_terms[m_near[i]];
    const auto p = calcShape( ekin, v, r.sr, r.si, r.a, r.ia );
    for ( unsigned k = 0; k < nSums; ++k ) {
      const unsigned l = k==jAbs ? 0 : 1;
      s[k] += r.c[k][0]*p.re[l] + r.c[k][1]*p.im[l];
      res.d4[k] += ncabs( r.c[k][0] )*p.d4re + ncabs( r.c[k][1] )*p.d4im;
    }
    if ( ekin < kFadeRest[1] && ( r.r[0] || r.r[1] ) )
      close.push_back( Close{ &r, p.re[1], p.im[1] } );
  }
  res.sums = { s[jAbs], s[jRe], s[jIm], s[jScat], {} };

  //Averages of products minus products of averages, for all pairs with the same
  //nuclide and spin state:
  //r_i*conj(r_j)*((P_i-conj(P_j))/(conj(p_j)-p_i)-P_i*conj(P_j))
  for ( auto i : ncrange( close.size() ) ) {
    const auto& a = close[i];
    for ( auto j : ncrange( i, close.size() ) ) {
      const auto& b = close[j];
      if ( a.term->group != b.term->group )
        continue;
      const double f = i == j ? 1.0 : 2.0;
      const double *ra = a.term->r, *rb = b.term->r;
      const double rr = f*( ra[0]*rb[0] + ra[1]*rb[1] );
      const double ri = f*( ra[1]*rb[0] - ra[0]*rb[1] );
      const double x = b.term->ekin-a.term->ekin, y = b.term->hw+a.term->hw;
      const double in = 1.0/( x*x + y*y );
      const auto dr = a.re-b.re, di = a.im+b.im;
      res.sums.rest += ( rr*( ( x*in )*dr + ( y*in )*di
                              - ( a.re*b.re + a.im*b.im ) )
                         + ri*( ( y*in )*dr - ( x*in )*di
                                + ( a.im*b.re - a.re*b.im ) ) );
    }
  }
}

namespace NCRYSTAL_NAMESPACE {
  namespace AtomCurves {
    namespace {

      //Start at index i and return the largest j<n for which fits(i,j) is true,
      //assuming that there is only one such j, and that i+1 always fits:
      template<class TFct>
      std::size_t farthestFit( std::size_t i, std::size_t n, const TFct& fits )
      {
        std::size_t lo = 1, hi = 2;
        while ( i+hi < n && fits( i, i+hi ) ) {
          lo = hi;
          hi *= 2;
        }
        hi = std::min( hi, n-i );
        while ( lo+1 < hi ) {
          const std::size_t m = ( lo+hi )/2;
          ( fits( i, i+m ) ? lo : hi ) = m;
        }
        return i+lo;
      }

      //All curves at the same energies:
      struct Points { VectD ekin; std::vector<Values> values; };

      //Error of a sum which gives an error of 1, relative to all scattering or
      //absorption:
      std::array<double,nSums> scalesOfSums( const Values& v, double ekin )
      {
        const double s = v.scat.v, b2 = ncsquare( v.re.v )+ncsquare( v.im.v );
        const double bmin2 = s*( 0.25/k4Pi );//if mostly incoherent
        std::array<double,nSums> res;
        res[jAbs] = v.abs.v + 0.01*s*std::sqrt( ekin );
        res[jRe] = 0.5*s/( 2.0*k4Pi*std::sqrt( ncmax( b2, bmin2 ) ) );
        res[jIm] = kInfinity;//small, or given by the others
        res[jScat] = 0.5*s;
        return res;
      }

    }
  }
}

NCAC::detail::WeidemanCoeffs::WeidemanCoeffs()
  : l( std::sqrt( N/kSqrt2 ) )
{
  constexpr int m = 2*N;
  for ( auto n : ncrange( N ) ) {
    StableSum sum;
    for ( auto k : ncrange( 1-m, m ) ) {
      const double th = k*kPi/m, t = l*std::tan( 0.5*th );
      sum.add( std::exp( -t*t )*( l*l + t*t )*std::cos( ( n+1 )*th ) );
    }
    a[n] = sum.sum()/( 2*m );
  }
}

NC::VectD NCAC::ResonanceSums::smoothEnergies() const
{
  std::size_t n = m_knots.size();
  while ( n > 2 && m_knots[n-2] > kMaxEkin )
    --n;
  std::vector<std::array<double,nSums>> tol( n );
  Result res;
  for ( auto i : ncrange( n ) ) {
    const double e = ncclamp( m_knots[i], kMinEkin, kMaxEkin );
    eval( e, res );
    Values v;
    v.abs.v = ncabs( res.sums.abs.v );
    v.re = res.sums.re;
    v.im = res.sums.im;
    v.scat.v = ncabs( res.sums.scat.v ) + 1e-3;
    tol[i] = scalesOfSums( v, e );
    for ( auto& t : tol[i] )
      t *= 0.2*curveTolerance( e );
  }
  auto fits = [this,&tol]( std::size_t i, std::size_t j )
  {
    const double x0 = m_knots[i], w = m_knots[j]-x0;
    for ( unsigned k = 0; k < nSums; ++k ) {
      double c[4];
      hermiteCubic( w, m_smooth[nSums*i+k], m_smooth[nSums*j+k], c );
      for ( auto m : ncrange( i+1, j ) )
        if ( ncabs( evalCubic( c, ( m_knots[m]-x0 )/w )
                    - m_smooth[nSums*m+k].v ) > tol[m][k] )
          return false;
    }
    return true;
  };
  VectD result;
  for ( std::size_t i = farthestFit( 0, n, fits ); i+1 < n;
        i = farthestFit( i, n, fits ) )
    result.push_back( m_knots[i] );
  return result;
}

namespace NCRYSTAL_NAMESPACE {
  namespace AtomCurves {
    namespace {
      Points calcPoints( const DefinitionData& def, Temperature temp )
      {
        //The step to the next energy follows from the error of cubics, which is
        //the fourth derivative times step^4/384, so all energies which are
        //evaluated are also used. The tolerance has a safety factor of 4, i.e.
        //steps are shorter by 1.4.
        const ResonanceSums resSums( def, temp );
        ResonanceSums::Result r;
        double maxstep = 0.0;//at the last energy
        std::array<double,nSums> itol = {};//384/tolerance of sums at the last energy
        auto eval = [&]( double e )
        {
          resSums.eval( e, r );
          const auto v = valuesFromSums( def, r.sums, e );
          const auto scales = scalesOfSums( v, e );
          double x = 1e-300;
          for ( auto k : ncrange( nSums ) ) {
            itol[k] = 4.0/( 384.0*curveTolerance( e )*scales[k] );
            x = ncmax( x, r.d4[k]*itol[k] );
          }
          //Smooth functions of log(E) need steps relative to E as well, which
          //are shorter where there is a gradual change to averages:
          maxstep = ncmin( 1.0/std::sqrt( std::sqrt( x ) ),
                           e*( e < 0.999999*kFadeEkin ? 0.7 : 0.05 ) );
          return v;
        };

        Points res;
        auto noInc = [&def]( const Values& v )
        {
          return v.inc.v <= def.incAdd + 1e-4*v.scat.v;
        };
        auto add = [&]( double e, const Values& v )
        {
          if ( !res.ekin.empty() && noInc( v ) != noInc( res.values.back() ) ) {
            //Where incoherent scattering reaches zero, the slope changes at
            //once, so find the energy:
            const auto keep_step = maxstep;
            const auto keep_itol = itol;
            double e0 = res.ekin.back(), e1 = e;
            Values v0 = res.values.back(), v1 = v;
            const double efirst = e0;
            for ( auto i : ncrange( 7 ) ) {
              (void)i;
              const double em = 0.5*( e0+e1 );
              const auto vm = eval( em );
              const bool below = noInc( vm ) == noInc( v0 );
              ( below ? e0 : e1 ) = em;
              ( below ? v0 : v1 ) = vm;
            }
            if ( e0 > efirst ) {
              res.ekin.push_back( e0 );
              res.values.push_back( v0 );
            }
            if ( e1 < e ) {
              res.ekin.push_back( e1 );
              res.values.push_back( v1 );
            }
            maxstep = keep_step;
            itol = keep_itol;
          }
          res.ekin.push_back( e );
          res.values.push_back( v );
        };

        //Energies to include: the ends, where the smooth part and the tolerance
        //change, and resonances unless they are too weak:
        struct Fixed { double ekin, core; const ResonanceSums::Term* term; };
        std::vector<Fixed> fixed;
        for ( double e : { kMinEkin, kRefEkin, 5.0, 20.0,
                           kFadeEkin, kMaxEkin } )
          fixed.push_back( Fixed{ e, 0.0, nullptr } );
        for ( auto& t : resSums.terms() )
          if ( t.ekin > 10.0*kMinEkin && t.ekin < kMaxEkin )
            fixed.push_back( Fixed{ t.ekin, 5.0*t.sr/t.ia + 0.5*t.hw, &t } );
        for ( double e : resSums.smoothEnergies() )
          if ( e > 10.0*kMinEkin && e < kMaxEkin )
            fixed.push_back( Fixed{ e, 0.0, nullptr } );
        std::stable_sort( fixed.begin(), fixed.end(),
                          []( const Fixed& a, const Fixed& b )
                          { return a.ekin < b.ekin; } );

        double e0 = kMinEkin;
        add( e0, eval( e0 ) );
        double h0 = maxstep;
        for ( auto& f : fixed ) {
          const double e1 = f.ekin;
          if ( e1-e0 < 1e-9*e1 )
            continue;
          if ( f.term ) {
            //The step needed at its peak, for this resonance alone:
            const double w = 0.5*f.term->ia/std::sqrt( e1 );
            const double y2 = 1.0 + ncsquare( f.term->hw*w );
            double x = 1e-300;
            for ( auto k : ncrange( nSums ) )
              x = ncmax( x, itol[k]*( ncabs( f.term->c[k][0] )
                                      + ncabs( f.term->c[k][1] ) ) );
            x *= ( ncsquare( w*w )*w
                   *( 21.0/( 2.0*y2-1.0 ) + 24.0/( y2*y2*std::sqrt( y2 ) ) ) );
            const double h = 1.0/std::sqrt( std::sqrt( x ) );
            if ( h > 3.0*f.core || ( h > 0.7*h0 && e1-e0 < 0.5*h0 ) )
              continue;
          }
          const auto v1 = eval( e1 );
          const double h1 = maxstep;
          //Go from e0 to e1. The steps change gradually from h0 to h1, and are
          //h1 within the core of a resonance at e1.
          while ( true ) {
            const double left = e1-e0;
            const double core = h1 < h0 ? ncmin( f.core, left ) : 0.0;
            const double outer = left-core, ratio = h1/h0, lr = std::log( ratio );
            const bool same = ncabs( ratio-1.0 ) < 1e-3;
            const double nouter = same ? outer/h0 : outer*lr/( h1-h0 );
            const double nsteps = nouter + core/h1;
            if ( !( nsteps > 1.0 ) )
              break;
            const double shorter = std::ceil( nsteps )/nsteps, n = nouter*shorter;
            double d;
            if ( n <= 1.0 )
              d = outer > 0.3*h1 ? outer : outer+h1/shorter;
            else
              d = same ? outer/n : outer/( ratio-1.0 )*std::expm1( lr/n );
            d = ncmin( ncmax( d, 0.1*ncmin( h0, h1 ) ), 0.999*left );
            const auto v = eval( e0+d );
            const double h = maxstep;
            if ( d*d > 0.9*h0*h ) {
              //The curves change faster than expected:
              const double r0 = std::sqrt( h0 ), em = e0+d*r0/( r0+std::sqrt( h ) );
              add( em, eval( em ) );
            }
            e0 += d;
            h0 = h;
            add( e0, v );
          }
          e0 = e1;
          h0 = h1;
          add( e0, v1 );
        }

        //Gradual change to averages, and nothing but averages above:
        for ( std::size_t i = res.ekin.size(); i > 0 && res.ekin[i-1] > kFadeEkin; --i ) {
          const double e = res.ekin[i-1];
          auto& v = res.values[i-1];
          const auto avr = averageValues( def, e );
          const auto f1 = smoothLogStep( e, kFadeEkin, kMaxEkin );
          const auto f0 = ValDer{ 1.0, 0.0 } - f1;
          auto mix = [&f0,&f1]( ValDer a, ValDer b ) { return f0*a + f1*b; };
          v.abs = mix( v.abs, avr.abs );
          v.re = mix( v.re, avr.re );
          v.im = mix( v.im, avr.im );
          v.scat = mix( v.scat, avr.scat );
          v.inc = positive( v.scat - k4Pi*( v.re*v.re + v.im*v.im ) );
        }
        double elast = kMaxEkin;
        for ( auto& n : def.nuclides )
          for ( auto& a : n.average )
            if ( !a.x().empty() )
              elast = ncmax( elast, std::exp( a.x().back() ) );
        constexpr double npoints_factor2 = 8.0;
        const double l = std::log2( elast/kMaxEkin );
        const auto n = static_cast<unsigned>( std::ceil( npoints_factor2*l-1e-6 ) );
        for ( auto i : ncrange( n ) ) {
          const double e = kMaxEkin*std::exp2( l*( i+1 )/n );
          res.ekin.push_back( e );
          res.values.push_back( averageValues( def, e ) );
        }
        return res;
      }

      //Curve through as few of the points as possible, i.e. a point is left out
      //if the curve is within the tolerance there. Point ikeep is not left out.
      //Slopes are limited, so that the curve is never negative between points
      //which are not.
      CubicCurve thinnedCurve( const VectD& x, const std::vector<ValDer>& y,
                               const VectD& tol, std::size_t ikeep )
      {
        nc_assert( x.size() >= 2 && y.size() == x.size() && tol.size() == x.size() );
        auto interval = [&]( std::size_t j, std::size_t k, double* c )
        {
          const double w = x[k]-x[j];
          auto a = y[j], b = y[k];
          if ( a.v >= 0.0 && b.v >= 0.0 ) {
            a.d = ncmax( a.d, -3.0*a.v/w );
            b.d = ncmin( b.d, 3.0*b.v/w );
          }
          hermiteCubic( w, a, b, c );
        };
        auto fits = [&]( std::size_t j, std::size_t k )
        {
          if ( j < ikeep && k > ikeep )
            return false;
          double c[4];
          interval( j, k, c );
          const double iw = 1.0/( x[k]-x[j] );
          for ( auto m : ncrange( j+1, k ) )
            if ( !( ncabs( evalCubic( c, ( x[m]-x[j] )*iw )-y[m].v ) <= tol[m] ) )
              return false;
          return true;
        };
        CubicCurve res;
        res.x.push_back( x.front() );
        std::size_t i = 0;
        while ( i+1 < x.size() ) {
          const std::size_t j = farthestFit( i, x.size(), fits );
          double c[4];
          interval( i, j, c );
          res.x.push_back( x[j] );
          res.c.insert( res.c.end(), std::begin(c), std::end(c) );
          i = j;
        }
        res.x.shrink_to_fit();
        res.c.shrink_to_fit();
        return res;
      }
    }
  }
}

std::array<NC::CubicCurve,NCAC::nCurves>
NCAC::calcCurves( const DefinitionData& def, Temperature temp )
{
  const auto p = calcPoints( def, temp );
  const std::size_t n = p.ekin.size();
  const auto itref = std::lower_bound( p.ekin.begin(), p.ekin.end(),
                                       ( 1.0-1e-8 )*kRefEkin );
  const std::size_t iref = std::distance( p.ekin.begin(), itref );
  std::vector<ValDer> y( n );
  VectD tol( n );
  std::array<CubicCurve,nCurves> res;
  for ( auto icurve : ncrange( nCurves ) ) {
    for ( auto i : ncrange( n ) ) {
      const auto& v = p.values[i];
      const double e = p.ekin[i], t = 0.5*curveTolerance( e );
      switch ( icurve ) {
      case iAbs:
        y[i] = v.abs;
        tol[i] = t*( v.abs.v + 0.01*v.scat.v*std::sqrt( e ) );
        break;
      case iInc:
        y[i] = v.inc;
        tol[i] = t*v.scat.v;
        break;
      default:
        y[i] = icurve == iRe ? v.re : v.im;
        tol[i] = 0.5*t*std::sqrt( v.scat.v/k4Pi );
      }
    }
    res[icurve] = thinnedCurve( p.ekin, y, tol, iref );
  }
  return res;
}
