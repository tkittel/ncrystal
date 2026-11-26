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

//Windows /arch:AVX2 twin of NCFreeGasSampler_FMA.hh (no-op elsewhere), cf.
//NCFMADispatch.hh.

#ifndef NCrystal_GaussOnSphere_FMA_hh
#define NCrystal_GaussOnSphere_FMA_hh

#include "NCrystal/internal/utils/NCFMADispatch.hh"
#include "NCrystal/internal/utils/NCMath.hh"

//Closed form of GaussOnSphere circle integrals, as an FMA dispatched kernel
//with explicit ncfma, so results do not depend on compiler contractions (and
//the single and batched evaluations agree exactly).

namespace NCRYSTAL_NAMESPACE {
#ifndef NCRYSTAL_WIN_FMA
  namespace {
#endif
    //Indices of the parameters (cf. GaussOnSphere::set):
    enum : unsigned { gcf_cta, gcf_k1, gcf_k2, gcf_s4, gcf_lim, gcf_invs2,
                      gcf_spla, gcf_splinvd, gcf_npars };

    //Whether the closed form is valid: conditions of Eqs. 37-38 of the elastic
    //paper (CPC 267 (2021) 108082), followed by a first order estimate of the
    //relative error of the uncorrected closed form from 1-cos(t)~t^2/2, which
    //changes cos(delta) by u^2/(6sasg), with u=cos(delta_0)-cos(delta):
    //E[u^2]/(6sigma^2 sasg) <= prec/2, with E[u^2] <= min(0.75sigma^4,umax^2/5)
    //(the correction in gosClosedForm makes actual errors much smaller). No
    //short-circuiting, so loops using it can be vectorised:
    ncforceinline bool gosClosedFormValid( double cd, double sasg, double cacg,
                                           const double* pars )
    {
      const double umax = cd - pars[gcf_cta];
      return ( int( cd > pars[gcf_cta] ) & int( sasg >= 1e-14 )
               & int( pars[gcf_k2] > ncfma( pars[gcf_k1], sasg, cacg ) )
               & int( ncmin( pars[gcf_s4], 0.2 * umax * umax )
                      <= pars[gcf_lim] * sasg ) ) != 0;
    }

    //Max number of circles per gosClosedForm call:
    constexpr std::size_t gcf_nmax = 64;

    NCRYSTAL_FMADISPATCH_WINFMA_DECLARE(
      void, gosClosedForm,
      ( std::size_t n, const double* ncrestrict cg,
        const double* ncrestrict ca, const double* ncrestrict sa,
        const double* ncrestrict pars, const double* ncrestrict tab,
        std::size_t tabnm2, double* ncrestrict sg, double* ncrestrict res )
    )

    //Circle integrals g for n<=gcf_nmax circles (cf.
    //GaussOnSphere::circleIntegral) via the closed form,
    //g=sqrt(u*sa/sg)*F(x)*(1+u*E[v^2]/(4sasg)), with x=cos(delta_0)=ca*cg+sa*sg
    //and u=x-cos(truncangle) (see GaussOnSphere::closedFormF). Sets res[i]=-1
    //where the closed form is not valid, and sg[i]=sqrt(1-cg[i]^2). F is a
    //cubic spline with tabnm2+2 nodes, given by tab as interleaved values and
    //second derivatives over 6. E[v^2] with weight exp(-a*v^2) on [0,1],
    //a=u/sigma^2, goes from 1/3 (a=0) to 1/(2a), and the rational fit below is
    //within 2.2% of it. For auto-vectorisation, all but the last loop (the
    //spline) are without branches and with all values used unconditionally,
    //using a validity mask m (1 or 0) and harmless values where m=0.
    NCRYSTAL_FMADISPATCH_DECLARATOR(void,gosClosedForm)
    ( std::size_t n, const double* ncrestrict cg,
      const double* ncrestrict ca, const double* ncrestrict sa,
      const double* ncrestrict pars, const double* ncrestrict tab,
      std::size_t tabnm2, double* ncrestrict sg, double* ncrestrict res )
    {
      NCRYSTAL_FMADISPATCH_WINFMA_FORWARD(
        gosClosedForm, (n,cg,ca,sa,pars,tab,tabnm2,sg,res) );
      nc_assert( n <= gcf_nmax );
      const double cta = pars[gcf_cta];
      double sasg[gcf_nmax], cd[gcf_nmax], m[gcf_nmax];
      double fact[gcf_nmax], xs[gcf_nmax];
      for ( std::size_t i = 0; i < n; ++i ) {
        const double sgi = std::sqrt( ncfma( -cg[i], cg[i], 1.0 ) );
        sg[i] = sgi;
        sasg[i] = sa[i] * sgi;
        cd[i] = ncfma( ca[i], cg[i], sasg[i] );
      }
      for ( std::size_t i = 0; i < n; ++i )
        m[i] = ( gosClosedFormValid( cd[i], sasg[i], ca[i] * cg[i], pars )
                 ? 1.0 : 0.0 );
      for ( std::size_t i = 0; i < n; ++i ) {
        //u=0 where m=0, so the tiny values (which do not change sasg and sg
        //where m=1) just prevent divisions by zero. Masking is exact (also if
        //contracted):
        const double u = ( cd[i] - cta ) * m[i];
        const double av = u * pars[gcf_invs2];
        const double num = ncfma( 0.347, av, 1.0 );
        const double den = ncfma( av, ncfma( 0.694, av, 1.55 ), 3.0 );
        const double corr = 1.0 + ( u * num ) / ( 4.0 * ( sasg[i] + 1e-300 )
                                                  * den );
        fact[i] = corr * std::sqrt( u * sa[i] / ( sg[i] + 1e-300 ) );
        const double cd_safe = m[i] * cd[i] + ( 1.0 - m[i] ) * cta;
        xs[i] = ( cd_safe - pars[gcf_spla] ) * pars[gcf_splinvd];
      }
      for ( std::size_t i = 0; i < n; ++i ) {
        //Spline (as CubicSpline::evalUnbounded):
        const std::size_t idx = ncmin( static_cast<std::size_t>( xs[i] ),
                                       tabnm2 );
        const double b = xs[i] - static_cast<double>( idx );
        const double a = 1.0 - b;
        const double* t = tab + 2 * idx;
        const double aa = a * ncfma( a, a, -1.0 );
        const double bb = b * ncfma( b, b, -1.0 );
        const double F = ncfma( aa, t[1], ncfma( bb, t[3],
                                                 ncfma( a, t[0], b * t[2] ) ) );
        res[i] = m[i] > 0.0 ? F * fact[i] : -1.0;
      }
    }

#ifndef NCRYSTAL_WIN_FMA
  }
#endif
}

#endif
