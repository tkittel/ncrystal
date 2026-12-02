#ifndef NCrystal_TestRand_h
#define NCrystal_TestRand_h

/******************************************************************************/
/*                                                                            */
/*  This file is part of NCrystal (see https://mctools.github.io/ncrystal/)   */
/*                                                                            */
/*  Copyright 2015-2026 NCrystal developers                                   */
/*                                                                            */
/*  Licensed under the Apache License, Version 2.0 (the "License");           */
/*  you may not use this file except in compliance with the License.          */
/*  You may obtain a copy of the License at                                   */
/*                                                                            */
/*      http://www.apache.org/licenses/LICENSE-2.0                            */
/*                                                                            */
/*  Unless required by applicable law or agreed to in writing, software       */
/*  distributed under the License is distributed on an "AS IS" BASIS,         */
/*  WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.  */
/*  See the License for the specific language governing permissions and       */
/*  limitations under the License.                                            */
/*                                                                            */
/******************************************************************************/

#include <stdint.h>

/* Dummy deterministic random numbers for tests, in (0,1]: xoroshiro128+ */
/* seeded via splitmix64 (public domain code by D. Blackman and S.       */
/* Vigna), as in RandXRSRImpl. See NCRandUtils.hh for details.           */

typedef struct { uint64_t s[2]; } nctest_rand_t;

static uint64_t nctest_rand_splitmix64( uint64_t * x )
{
  uint64_t z = ( *x += 0x9e3779b97f4a7c15ULL );
  z = ( z ^ ( z >> 30 ) ) * 0xbf58476d1ce4e5b9ULL;
  z = ( z ^ ( z >> 27 ) ) * 0x94d049bb133111ebULL;
  return z ^ ( z >> 31 );
}

static uint64_t nctest_rand_next64( nctest_rand_t * r )
{
  const uint64_t s0 = r->s[0];
  uint64_t s1 = r->s[1];
  const uint64_t result = s0 + s1;
  s1 ^= s0;
  r->s[0] = ( ( s0 << 55 ) | ( s0 >> 9 ) ) ^ s1 ^ ( s1 << 14 );
  r->s[1] = ( s1 << 36 ) | ( s1 >> 28 );
  return result;
}

static nctest_rand_t nctest_rand_create( uint64_t seed )
{
  nctest_rand_t r;
  int i;
  r.s[0] = nctest_rand_splitmix64( &seed );
  r.s[1] = nctest_rand_splitmix64( &seed );
  for ( i = 0; i < 10; ++i )
    (void)nctest_rand_next64( &r );
  return r;
}

/* Uniformly in (0,1], like NCrystal's RNGs: */
static double nctest_rand_generate( nctest_rand_t * r )
{
  const uint64_t x = nctest_rand_next64( r );
  const double r1 = (double)( x >> 11 ) * ( 1.0 / 9007199254740992.0 );
  const double r2 = (double)( x & 0x7FF ) * ( 1.0 / 18446744073709551616.0 );
  return ( 1.0 - r1 ) - r2;
}

#endif
