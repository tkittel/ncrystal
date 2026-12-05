#ifndef NCrystal_VDOSToScatKnl_FMA_hh
#define NCrystal_VDOSToScatKnl_FMA_hh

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
#ifndef NCRYSTAL_WIN_FMA
  namespace {
#endif

    //Max number of orders per vdosScatKnlAccumulateChunk call:
    constexpr unsigned vdosScatKnlChunkSize = 32;

    NCRYSTAL_FMADISPATCH_WINFMA_DECLARE(
      void, vdosScatKnlAccumulateChunk,
      ( double* ncrestrict sab, std::size_t nalpha, std::size_t nbeta,
        const double* ncrestrict af, const double* ncrestrict ge,
        const std::size_t* ncrestrict win, unsigned norders )
    )

    //Adds af[k][ialpha]*ge[k][ibeta] to S(ialpha,ibeta), with explicit ncfma
    //and in increasing k, for norders (<= vdosScatKnlChunkSize) orders k. Rows
    //af[k] (ge[k]) have nalpha (nbeta) rounded up to a multiple of 8 (4)
    //entries, zero outside the windows win[4k..4k+1] (win[4k+2..4k+3]) of
    //[begin,end) indices. S is processed in 4x8 (beta,alpha) tiles kept in
    //local memory over all k, so each element gets the same ncfma sequence as
    //when adding one order at a time. Used in fillSABFromVDOS.
    NCRYSTAL_FMADISPATCH_DECLARATOR(void,vdosScatKnlAccumulateChunk)
    ( double* ncrestrict sab, std::size_t nalpha, std::size_t nbeta,
      const double* ncrestrict af, const double* ncrestrict ge,
      const std::size_t* ncrestrict win, unsigned norders )
    {
      NCRYSTAL_FMADISPATCH_WINFMA_FORWARD( vdosScatKnlAccumulateChunk,
                                           (sab,nalpha,nbeta,af,ge,
                                            win,norders) );
      nc_assert( norders <= vdosScatKnlChunkSize );
      const std::size_t nalphaP = ( nalpha + 7 ) / 8 * 8;
      const std::size_t nbetaP = ( nbeta + 3 ) / 4 * 4;
#ifdef __wasm__
      //ncfma is slow in wasm, so skip elements where it would return s
      //unchanged: |f*g| below half an ulp of s, with a margin for rounding and
      //underflow. The result is identical; it only saves time in wasm.
      //Constants are 2^55 and 2^-1021:
      constexpr double k1 = 36028797018963968.0;
      constexpr double k2 = 2.0 * std::numeric_limits<double>::min();
#endif
      unsigned sel[vdosScatKnlChunkSize];
      for ( std::size_t b0 = 0; b0 < nbeta; b0 += 4 ) {
        //Orders contributing to this strip of 4 beta rows:
        unsigned nsel = 0;
        std::size_t aB = nalpha;
        std::size_t aE = 0;
        for ( unsigned k = 0; k < norders; ++k ) {
          const std::size_t * w = win + 4*k;
          if ( w[3] <= b0 || w[2] >= b0 + 4 )
            continue;
          sel[nsel++] = k;
          aB = ( w[0] < aB ? w[0] : aB );
          aE = ( w[1] > aE ? w[1] : aE );
        }
        const std::size_t nb = ( nbeta - b0 < 4 ? nbeta - b0 : 4 );
        for ( std::size_t a0 = aB / 8 * 8; a0 < aE; a0 += 8 ) {
          const std::size_t na = ( nalpha - a0 < 8 ? nalpha - a0 : 8 );
          double s[4][8];
          for ( std::size_t i = 0; i < 4; ++i )
            for ( std::size_t j = 0; j < 8; ++j )
              s[i][j] = ( i < nb && j < na ? sab[(b0+i)*nalpha+a0+j] : 0.0 );
          for ( unsigned isel = 0; isel < nsel; ++isel ) {
            const unsigned k = sel[isel];
            if ( win[4*k+1] <= a0 || win[4*k] >= a0 + 8 )
              continue;
            const double * f = af + k * nalphaP + a0;
            const double * g = ge + k * nbetaP + b0;
            for ( std::size_t i = 0; i < 4; ++i ) {
#ifdef __wasm__
              if ( !g[i] )
                continue;
#endif
              for ( std::size_t j = 0; j < 8; ++j ) {
#ifdef __wasm__
                if ( ncabs( f[j] * g[i] ) * k1 + k2 < ncabs( s[i][j] ) )
                  continue;
#endif
                s[i][j] = ncfma( f[j], g[i], s[i][j] );
              }
            }
          }
          for ( std::size_t i = 0; i < nb; ++i )
            for ( std::size_t j = 0; j < na; ++j )
              sab[(b0+i)*nalpha+a0+j] = s[i][j];
        }
      }
    }

#ifndef NCRYSTAL_WIN_FMA
  }
#endif
}

#endif
