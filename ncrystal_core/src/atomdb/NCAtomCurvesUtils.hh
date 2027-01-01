#ifndef NCrystal_AtomCurvesUtils_hh
#define NCrystal_AtomCurvesUtils_hh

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

#include "NCrystal/internal/utils/NCMath.hh"

namespace NCRYSTAL_NAMESPACE {

  namespace AtomCurves {

    //Value and derivative:
    struct ValDer { double v = 0.0, d = 0.0; };
    inline ValDer operator+( ValDer a, ValDer b ) { return { a.v+b.v, a.d+b.d }; }
    inline ValDer operator-( ValDer a, ValDer b ) { return { a.v-b.v, a.d-b.d }; }
    inline ValDer operator*( double a, ValDer b ) { return { a*b.v, a*b.d }; }
    inline ValDer operator*( ValDer a, ValDer b )
    {
      return { a.v*b.v, a.d*b.v+a.v*b.d };
    }
    inline ValDer& operator+=( ValDer& a, ValDer b ) { return a = a+b; }
    inline ValDer positive( ValDer x ) { return x.v > 0.0 ? x : ValDer{}; }

    //Coefficients (as in CubicCurve) of the cubic with the given values and
    //slopes at the ends of an interval of width w:
    inline void hermiteCubic( double w, ValDer a, ValDer b, double* c )
    {
      const double dv = b.v-a.v, d0 = w*a.d, d1 = w*b.d;
      c[0] = a.v;
      c[1] = d0;
      c[2] = 3.0*dv - 2.0*d0 - d1;
      c[3] = d0 + d1 - 2.0*dv;
    }

    inline double evalCubic( const double* c, double u )
    {
      return c[0] + u*( c[1] + u*( c[2] + u*c[3] ) );
    }

    //Smooth function from 0 at x<=0 to 1 at x>=1. Here dxde is dx/dE, and the
    //result has the derivative in E:
    inline ValDer smoothStep( double x, double dxde )
    {
      if ( !( x > 0.0 ) )
        return { 0.0, 0.0 };
      if ( !( x < 1.0 ) )
        return { 1.0, 0.0 };
      return { x*x*( 3.0-2.0*x ), 6.0*x*( 1.0-x )*dxde };
    }

    //Same from e0 to e1, evenly in log(e):
    inline ValDer smoothLogStep( double e, double e0, double e1 )
    {
      const double k = 1.0/std::log( e1/e0 );
      return smoothStep( std::log( e/e0 )*k, k/e );
    }

    //The averages of P(E)=1/(E0-i*W-E) over the thermal motion of the atoms
    //(free gas), for absorption (index 0) and for scattering (index 1), with
    //their derivatives. With E=v^2, E0-i*W=s^2, and a=kT/A, the relative speed
    //v' has a density proportional to
    //(v'/v)*(exp(-(v'-v)^2/a)-exp(-(v'+v)^2/a)), which includes that collisions
    //are more frequent at higher relative speed. This is the average for
    //absorption*sqrt(E), with another v'/v. That for scattering has another
    //v'^2/(v^2+a/2), i.e. it leaves out the change of a constant cross section
    //with temperature, which scattering kernels provide. Both follow from the
    //average of 1/(s-v') over a Gaussian, which is i*sqrt(pi)*w(z)/sqrt(a) with
    //z=(v-s)/sqrt(a) and w(z)=exp(-z^2)*erfc(-iz) (Faddeeva function).
    struct Shape {
      ValDer re[2], im[2];
      double d4re, d4im;//upper bounds of the fourth derivatives
    };

    //Here v=sqrt(ekin), s=sr+i*si and ia=1/sqrt(a). Relative precision ~2e-5:
    Shape calcShape( double ekin, double v, double sr, double si,
                     double a, double ia );

  }
}


////////////////////////////
// Inline implementations //
////////////////////////////

namespace NCRYSTAL_NAMESPACE {

  namespace AtomCurves {
    namespace detail {

      //Average of 1/(s-v') over the Gaussian, and its derivative in v:
      struct GaussAverage { double re, im, dre, dim; };

      //First N+1 terms of the expansion in 1/z, with z=x+iy and n=|z|^2:
      template<int N>
      inline GaussAverage seriesAverage( double x, double y, double n, double ia )
      {
        constexpr double c[5] = { 1.0, 0.5, 0.75, 1.875, 6.5625 };
        constexpr double d[5] = { 1.0, 1.5, 3.75, 13.125, 59.0625 };
        const double in = 1.0/n, a = x*in, b = -y*in;//1/z
        const double tr = a*a - b*b, ti = 2.0*a*b;//1/z^2
        double pr = c[N], pi = 0.0, qr = d[N], qi = 0.0;
        for ( int k = N-1; k >= 0; --k ) {
          const double u = c[k] + pr*tr - pi*ti, w = d[k] + qr*tr - qi*ti;
          pi = pr*ti + pi*tr;
          pr = u;
          qi = qr*ti + qi*tr;
          qr = w;
        }
        return { -ia*( pr*a - pi*b ), -ia*( pr*b + pi*a ),
                 ia*ia*( qr*tr - qi*ti ), ia*ia*( qr*ti + qi*tr ) };
      }

      //Rational expansion of w(z) for Im(z)>=0 by J. A. C. Weideman, SIAM J.
      //Numer. Anal. 31 (1994) 1497, with coefficients from its defining
      //integrals by the trapezoidal rule.
      struct WeidemanCoeffs {
        static constexpr int N = 24;
        double l, a[N];
        WeidemanCoeffs();
      };

      inline GaussAverage faddeevaAverage( double x, double y, double ia )
      {
        static const WeidemanCoeffs wc;
        constexpr int N = WeidemanCoeffs::N;
        const double lp = wc.l+y, lm = wc.l-y, in = 1.0/( lp*lp + x*x );
        const double dr = lp*in, di = x*in;//1/(l-iz)
        const double ur = lm*dr - x*di, ui = lm*di + x*dr;//(l+iz)/(l-iz)
        double r = wc.a[N-1], i = 0.0;
        for ( int k = N-2; k >= 0; --k ) {
          const double t = r*ur - i*ui + wc.a[k];
          i = r*ui + i*ur;
          r = t;
        }
        const double tr = 2.0*( r*dr - i*di ) + kInvSqrtPi;
        const double ti = 2.0*( r*di + i*dr );
        const double wr = tr*dr - ti*di, wi = tr*di + ti*dr;
        //With the derivative w'=2i/sqrt(pi)-2zw:
        const double f = kSqrtPi*ia, g = -2.0*f*ia;
        return { -f*wi, f*wr, g*( kInvSqrtPi - x*wi - y*wr ), g*( x*wr - y*wi ) };
      }
    }
  }
}

inline NCrystal::AtomCurves::Shape
NCrystal::AtomCurves::calcShape( double ekin, double v, double sr, double si,
                                 double a, double ia )
{
  using namespace detail;
  constexpr double nseries = 30.0;
  const double y = -si*ia;
  const double x1 = ( v-sr )*ia, n1 = x1*x1 + y*y;
  const double x2 = -( v+sr )*ia, n2 = x2*x2 + y*y;
  const auto g = ( n1 > nseries ? seriesAverage<4>( x1, y, n1, ia )
                   : faddeevaAverage( x1, y, ia ) );
  //Matters little, except at low energy:
  const auto h = ( n2 > 1e4 ? seriesAverage<2>( x2, y, n2, ia )
                   : ( n2 > nseries ? seriesAverage<4>( x2, y, n2, ia )
                       : faddeevaAverage( x2, y, ia ) ) );
  Shape s;
  const double iv2 = 0.5/v, ie2 = 0.5/ekin;
  s.re[0].v = iv2*( g.re - h.re );
  s.im[0].v = iv2*( g.im - h.im );
  s.re[0].d = ie2*( 0.5*( g.dre + h.dre ) - s.re[0].v );
  s.im[0].d = ie2*( 0.5*( g.dim + h.dim ) - s.im[0].v );
  const double k = 1.0/( ekin + 0.5*a );
  const double pr = 0.5*( g.re + h.re ), pi = 0.5*( g.im + h.im );
  const double qr = 0.5*iv2*( g.dre - h.dre ), qi = 0.5*iv2*( g.dim - h.dim );
  s.re[1].v = k*( sr*pr - si*pi - 1.0 );
  s.im[1].v = k*( sr*pi + si*pr );
  s.re[1].d = k*( sr*qr - si*qi - s.re[1].v );
  s.im[1].d = k*( sr*qi + si*qr - s.im[1].v );
  const double w = ia*iv2, w2 = w*w, w5 = w2*w2*w;
  if ( n1 > nseries ) {
    const double in = 1.0/n1, is = std::sqrt( in );
    s.d4re = 24.0*w5*in*in*is*( 1.0 + 20.0*in );
    s.d4im = s.d4re*ncmin( 1.0, 5.0*y*is );
  } else {
    const double in = 1.0/( n1+1.0 ), is = std::sqrt( in );
    const double core = 21.0*std::exp( -0.5*x1*x1 )/( 1.0 + 2.0*y*y );
    const double wing = 24.0*in*in*is;
    s.d4re = w5*( core + wing );
    s.d4im = w5*( core + wing*ncmin( 1.0, 5.0*y*is ) );
  }
  return s;
}

#endif
