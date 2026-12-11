#ifndef NCrystal_FillHKL_FMA_hh
#define NCrystal_FillHKL_FMA_hh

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
#include "NCrystal/internal/utils/NCMath.hh"

namespace NCRYSTAL_NAMESPACE {

  NCRYSTAL_FMADISPATCH_WINFMA_DECLARE(
    double, fillhkl_ksq,
    ( const double* factor, const unsigned* group_of_term, unsigned ngroups,
      int h, int k, int l )
  )
  NCRYSTAL_FMADISPATCH_WINFMA_DECLARE(
    double, fillhkl_ksq_approx,
    ( const double* m9, double h, double k, double l )
  )
  NCRYSTAL_FMADISPATCH_WINFMA_DECLARE(
    double, fillhkl_fsq,
    ( double* phre, double* phim, const double* xyz, const double* stepc,
      const double* steps, const double* factors, const std::size_t* nposarr,
      std::size_t nentries, int h, int k, int l, unsigned nsteps,
      int restart )
  )

  NCRYSTAL_FMADISPATCH_DECLARATOR_C(double,detail_fillhkl_ksq,fillhkl_ksq)
  ( const double* factor, const unsigned* group_of_term, unsigned ngroups,
    int h, int k, int l )
  {
    NCRYSTAL_FMADISPATCH_WINFMA_FORWARD(fillhkl_ksq,(factor,group_of_term,ngroups,h,k,l));
    //|k|^2 from a KSqCalc (NCLatticeUtils.hh): must stay identical to
    //KSqCalc::ksq. Only the fma chain rounds (and identically everywhere):
    const std::int64_t H = h, K = k, L = l;//(64 bit: exact for |h| < 1e9)
    const std::int64_t intpart[6] = { H*H, K*K, L*L, H*K, H*L, K*L };
    std::int64_t intsum[7] = { 0, 0, 0, 0, 0, 0, 0 };
    for ( unsigned t = 0; t < 6; ++t )
      intsum[group_of_term[t]] += intpart[t];
    double acc = 0.0;
    for ( unsigned g = 0; g < ngroups; ++g )
      acc = ncfma( factor[g], static_cast<double>( intsum[g] ), acc );
    return acc;
  }

  NCRYSTAL_FMADISPATCH_DECLARATOR_C(double,detail_fillhkl_ksq_approx,fillhkl_ksq_approx)
  ( const double* m9, double h, double k, double l )
  {
    NCRYSTAL_FMADISPATCH_WINFMA_FORWARD(fillhkl_ksq_approx,(m9,h,k,l));
    //Cheap |k|^2 = (rec_lat*hkl).mag2() with rec_lat given as its 9
    //row-major elements, for the loose preselection of the box loop only
    //(within rounding of the exact kernel, which has a 1e-5 slack there):
    const double r0 = ncfma( m9[0], h, ncfma( m9[1], k, m9[2]*l ) );
    const double r1 = ncfma( m9[3], h, ncfma( m9[4], k, m9[5]*l ) );
    const double r2 = ncfma( m9[6], h, ncfma( m9[7], k, m9[8]*l ) );
    return ncfma( r0, r0, ncfma( r1, r1, r2*r2 ) );
  }

  NCRYSTAL_FMADISPATCH_DECLARATOR_C(double,detail_fillhkl_fsq,fillhkl_fsq)
  ( double* phre, double* phim, const double* xyz, const double* stepc,
    const double* steps, const double* factors, const std::size_t* nposarr,
    std::size_t nentries, int h, int k, int l, unsigned nsteps,
    int restart )
  {
    NCRYSTAL_FMADISPATCH_WINFMA_FORWARD(fillhkl_fsq,
                                        (phre,phim,xyz,stepc,steps,factors,
                                         nposarr,nentries,h,k,l,nsteps,
                                         restart));
    //|F|^2 = re^2+im^2 with re+i*im = sum_i factors[i] * sum_j exp(2pi*i*phase_ij)
    //at hkl=(h,k,l), with phase_ij=hkl.dot(pos_ij). The phase factors of all
    //positions are kept in (phre,phim): with restart they are calculated
    //directly (sincos_2pix, which avoids multiplying with 2pi), otherwise they
    //are those of (h,k,l-nsteps) and are moved nsteps steps along l by
    //multiplication with exp(2pi*i*z) (stepc+i*steps). This makes a row of
    //hkl points along l much faster than sincos for each point. The terms
    //have magnitudes <=1, so plain sums are accurate. Products use explicit
    //fma, so results do not depend on contractions:
    std::size_t ntot = 0;
    for ( std::size_t i = 0; i < nentries; ++i )
      ntot += nposarr[i];
    if ( restart ) {
      const double dh = h, dk = k, dl = l;
      for ( std::size_t j = 0; j < ntot; ++j ) {
        const double* p = xyz + 3*j;
        const auto spcp = sincos_2pix( ncfma( dh, p[0],
                                              ncfma( dk, p[1], dl*p[2] ) ) );
        phre[j] = spcp.cos;
        phim[j] = spcp.sin;
      }
    } else {
      for ( unsigned s = 0; s < nsteps; ++s ) {
        for ( std::size_t j = 0; j < ntot; ++j ) {
          const double re = phre[j], im = phim[j];
          phre[j] = ncfma( re, stepc[j], -( im * steps[j] ) );
          phim[j] = ncfma( re, steps[j], im * stepc[j] );
        }
      }
    }
    double re(0.0), im(0.0);
    const double* pre = phre;
    const double* pim = phim;
    for ( std::size_t i = 0; i < nentries; ++i ) {
      double cs = 0.0, ss = 0.0;
      for ( std::size_t j = 0; j < nposarr[i]; ++j ) {
        cs += pre[j];
        ss += pim[j];
      }
      pre += nposarr[i];
      pim += nposarr[i];
      re = ncfma( factors[i], cs, re );
      im = ncfma( factors[i], ss, im );
    }
    return ncfma( re, re, im*im );
  }

}

#endif
