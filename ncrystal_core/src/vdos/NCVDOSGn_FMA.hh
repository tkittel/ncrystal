#ifndef NCrystal_VDOSGn_FMA_hh
#define NCrystal_VDOSGn_FMA_hh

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
#include "NCrystal/internal/utils/NCSpline.hh"

namespace NCRYSTAL_NAMESPACE {
#ifndef NCRYSTAL_WIN_FMA
  namespace {
#endif

    NCRYSTAL_FMADISPATCH_WINFMA_DECLARE(
      void, vdosGnInterpolateDensityRun,
      ( double* ncrestrict out, const double* ncrestrict f,
        const double* ncrestrict ix_as_dbl,
        const double* ncrestrict spec, std::size_t count )
    )

    //Array form of interpolateDensity's nclerp(spec[ix],spec[ix+1],f) call
    //in NCVDOSGn.cc; must match it bit for bit (see the debug assertion in
    //interpolateDensityMany there):
    NCRYSTAL_FMADISPATCH_DECLARATOR(void,vdosGnInterpolateDensityRun)
    ( double* ncrestrict out, const double* ncrestrict f,
      const double* ncrestrict ix_as_dbl,//indices, as double
      const double* ncrestrict spec, std::size_t count )
    {
      NCRYSTAL_FMADISPATCH_WINFMA_FORWARD(
        vdosGnInterpolateDensityRun, (out,f,ix_as_dbl,spec,count) );
      nc_assert( buffersDisjoint( out, count, f, count ) );
      nc_assert( buffersDisjoint( out, count, ix_as_dbl, count ) );
      nc_assert( buffersDisjoint( f, count, ix_as_dbl, count ) );
      for ( std::size_t k = 0; k < count; ++k ) {
        const std::size_t ix = static_cast<std::size_t>(ix_as_dbl[k]);
        out[k] = nclerp( spec[ix], spec[ix+1], f[k] );
      }
    }

    NCRYSTAL_FMADISPATCH_WINFMA_DECLARE(
      void, vdosGnInterpolateDensityCubicRun,
      ( double* ncrestrict out, const double* ncrestrict f,
        const double* ncrestrict ix_as_dbl,
        const double* ncrestrict cubic, std::size_t count )
    )

    //Array form of interpolateDensity's evalCubicU call for thinned orders;
    //must match it bit for bit:
    NCRYSTAL_FMADISPATCH_DECLARATOR(void,vdosGnInterpolateDensityCubicRun)
    ( double* ncrestrict out, const double* ncrestrict f,
      const double* ncrestrict ix_as_dbl,//indices, as double
      const double* ncrestrict cubic, std::size_t count )
    {
      NCRYSTAL_FMADISPATCH_WINFMA_FORWARD(
        vdosGnInterpolateDensityCubicRun, (out,f,ix_as_dbl,cubic,count) );
      nc_assert( buffersDisjoint( out, count, f, count ) );
      nc_assert( buffersDisjoint( out, count, ix_as_dbl, count ) );
      nc_assert( buffersDisjoint( f, count, ix_as_dbl, count ) );
      for ( std::size_t k = 0; k < count; ++k ) {
        out[k] = evalCubicU( cubic + 4 * static_cast<std::size_t>(ix_as_dbl[k]),
                             f[k] );
      }
    }

    NCRYSTAL_FMADISPATCH_WINFMA_DECLARE(
      void, vdosGnProjectOntoCoarserGridRun,
      ( double* ncrestrict out, const double* ncrestrict v, std::size_t n,
        unsigned long factor, unsigned long r0 )
    )

    //Accumulation loop of projectOntoCoarserGrid in NCVDOSGn.cc. The output
    //must be zero-initialised, with out[0] the coarse point at or below v[0],
    //which lies r0 fine bins above it. Factor is a power of 2, so all weights
    //are exact and the explicit fma makes the results independent of compiler
    //contractions:
    NCRYSTAL_FMADISPATCH_DECLARATOR(void,vdosGnProjectOntoCoarserGridRun)
    ( double* ncrestrict out, const double* ncrestrict v, std::size_t n,
      unsigned long factor, unsigned long r0 )
    {
      NCRYSTAL_FMADISPATCH_WINFMA_FORWARD(
        vdosGnProjectOntoCoarserGridRun, (out,v,n,factor,r0) );
      nc_assert( factor > 1 && ( factor & ( factor - 1 ) ) == 0 );
      nc_assert( r0 < factor );
      const double invf = 1.0 / static_cast<double>( factor );
      unsigned long r = r0;
      std::size_t m = 0;
      for ( std::size_t k = 0; k < n; ++k ) {
        const double w = v[k] * invf;
        const double hi = static_cast<double>( r ) * invf;
        out[m] = ncfma( w, 1.0 - hi, out[m] );
        if ( r )
          out[m+1] = ncfma( w, hi, out[m+1] );
        if ( ++r == factor ) {
          r = 0;
          ++m;
        }
      }
    }

    NCRYSTAL_FMADISPATCH_WINFMA_DECLARE(
      void, vdosGnRemoveHatWideningRun, ( double* c, std::size_t n, double k )
    )

    //Loop of removeHatWidening in NCVDOSGn.cc, c[j] -= k*(c[j+1]-2c[j]+c[j-1])
    //(zero outside the array) with negative results clamped to 0:
    NCRYSTAL_FMADISPATCH_DECLARATOR(void,vdosGnRemoveHatWideningRun)
    ( double* c, std::size_t n, double k )
    {
      NCRYSTAL_FMADISPATCH_WINFMA_FORWARD( vdosGnRemoveHatWideningRun,
                                           (c,n,k) );
      const double kc = 1.0 + 2.0 * k;
      double prev = 0.0;
      for ( std::size_t j = 0; j < n; ++j ) {
        const double cur = c[j];
        const double next = ( j + 1 < n ? c[j+1] : 0.0 );
        c[j] = ncmax( 0.0, ncfma( kc, cur, -k * ( next + prev ) ) );
        prev = cur;
      }
    }

#ifndef NCRYSTAL_WIN_FMA
  }
#endif
}

#endif
