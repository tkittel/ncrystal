#ifndef NCrystal_IsoXSUtils_FMA_hh
#define NCrystal_IsoXSUtils_FMA_hh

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

#include "NCrystal/internal/utils/NCFMADispatch.hh"
#include "NCrystal/internal/utils/NCIsoXSUtils.hh"

namespace NCRYSTAL_NAMESPACE {

  NCRYSTAL_FMADISPATCH_WINFMA_DECLARE(
    double, isoXSEvalInterval,
    ( const double* p, const double* q, const double* r, double e, double u )
  )
  NCRYSTAL_FMADISPATCH_DECLARATOR_C(double,detail_isoXSEvalInterval,
                                    isoXSEvalInterval)
  ( const double* p, const double* q, const double* r, double e, double u )
  {
    NCRYSTAL_FMADISPATCH_WINFMA_FORWARD(isoXSEvalInterval,(p,q,r,e,u));
    double exs = 0.0;
    if ( p )
      exs = evalCubicU( p, u );
    if ( q )
      exs = ncfma( std::sqrt( e ), evalCubicU( q, u ), exs );
    if ( !r )
      return exs / e;
    const double inv = 1.0 / e;
    return ncfma( *r, inv, exs ) * inv;
  }

  namespace {
    //Re-express c0+c1*u+c2*u^2+c3*u^3 with u=a+b*v as a cubic in v, and add s
    //times it to out:
    ncforceinline void addShiftedCubic( const double* c, double a, double b,
                                        double s, double* out )
    {
      const double t3 = c[3];
      //c2+3a*c3 and c1+a(2c2+3a*c3):
      const double t2 = ncfma( 3.0 * a, t3, c[2] );
      const double t1 = ncfma( a, ncfma( 3.0 * a, t3, 2.0 * c[2] ), c[1] );
      const double t0 = ncfma( a, ncfma( a, ncfma( a, t3, c[2] ), c[1] ), c[0] );
      out[0] = ncfma( s, t0, out[0] );
      out[1] = ncfma( s * b, t1, out[1] );
      out[2] = ncfma( s * b * b, t2, out[2] );
      out[3] = ncfma( s * b * b * b, t3, out[3] );
    }
  }

  NCRYSTAL_FMADISPATCH_WINFMA_DECLARE(
    void, isoXSAddTable,
    ( const double* E, std::size_t nE, double* p, double* q, double* r,
      double s, const double* Ei, std::size_t nEi, const double* pi,
      const double* qi, const double* ri, const double* tail )
  )

#ifndef NCRYSTAL_WIN_FMA
  namespace {
#endif

    //For mergeIsoXSTables: add s times a table (Ei,pi,qi,ri,tail) to the
    //coefficients p, q and r of the nE-1 intervals of the energies E, which
    //must include all nEi energies Ei. Pointers are nullptr for coefficients
    //which are absent (p, q and r only if no table has such terms, including
    //those from the tails). All energies are visited in order, so no searches
    //are needed:
    NCRYSTAL_FMADISPATCH_DECLARATOR(void,isoXSAddTable)
    ( const double* E, std::size_t nE, double* p, double* q, double* r,
      double s, const double* Ei, std::size_t nEi, const double* pi,
      const double* qi, const double* ri, const double* tail )
    {
      NCRYSTAL_FMADISPATCH_WINFMA_FORWARD(isoXSAddTable,(E,nE,p,q,r,s,Ei,nEi,
                                                         pi,qi,ri,tail));
      std::size_t j = 0;//number of Ei at or below lo
      for ( std::size_t k = 0; k + 1 < nE; ++k ) {
        const double lo = E[k], w = E[k+1] - lo;
        if ( j < nEi && !( lo < Ei[j] ) )
          ++j;
        if ( j == 0 ) {
          //e*xs = tail0*sqrt(e) + tail1*e, with e = lo + w*v:
          if ( q )
            q[4*k] = ncfma( s, tail[0], q[4*k] );
          if ( p ) {
            p[4*k] = ncfma( s * tail[1], lo, p[4*k] );
            p[4*k+1] = ncfma( s * tail[1], w, p[4*k+1] );
          }
        } else if ( j == nEi ) {
          //e*xs = tail3*e + tail2 + tail4/e:
          if ( p ) {
            p[4*k] = ncfma( s, ncfma( tail[3], lo, tail[2] ), p[4*k] );
            p[4*k+1] = ncfma( s * tail[3], w, p[4*k+1] );
          }
          if ( r )
            r[k] = ncfma( s, tail[4], r[k] );
        } else {
          const std::size_t i = j - 1;
          const double wi = Ei[j] - Ei[i];
          const double a = ( lo - Ei[i] ) / wi, b = w / wi;
          if ( pi )
            addShiftedCubic( pi + 4*i, a, b, s, p + 4*k );
          if ( qi )
            addShiftedCubic( qi + 4*i, a, b, s, q + 4*k );
          if ( ri )
            r[k] = ncfma( s, ri[i], r[k] );
        }
      }
    }

#ifndef NCRYSTAL_WIN_FMA
  }
#endif
}

#endif
