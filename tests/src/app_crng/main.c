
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

#include "NCrystal/ncrystal.h"
#include "NCTestUtils/NCTestRand.h"
#include <stdint.h>
#include <stdio.h>

//A small dummy stateful RNG in a form suitable for passing to
//ncrystal_samplescatter_rs.

double my_custom_rngfct( void * state_raw )
{
  const double res = nctest_rand_generate( (nctest_rand_t*)state_raw );
  printf("...custom_rng produces %g\n",res);
  return res;
}

static void print_state( const char * name, const nctest_rand_t * st )
{
  printf( "%s state: %08lx%08lx\n", name,
          (unsigned long)( st->s[0] >> 32 ),
          (unsigned long)( st->s[0] & 0xffffffffUL ) );
}

int main(int argc, char** argv) {
  (void)argc;
  (void)argv;

  ncrystal_scatter_t sc
    = ncrystal_create_scatter("stdlib::Al_sg225.ncmat;comp=bragg;dcutoff=2.2");

  const double indir[3] = { 0.0, 0.0, 1.0 };
  double ekin_final;
  double outdir[3];

  printf("reset stream1 state\n");
  nctest_rand_t stream1 = nctest_rand_create( 12345 );

  print_state("stream1",&stream1);
  printf("Requesting scatter (stream1)\n");
  ncrystal_samplescatter_rs( my_custom_rngfct, &stream1, sc,
                             0.025,
                             (const double (*)[3]) & indir,
                             &ekin_final,
                             (double (*)[3]) & outdir );
  print_state("stream1",&stream1);
  printf("Requesting scatter (stream1)\n");
  ncrystal_samplescatter_rs( my_custom_rngfct, &stream1, sc,
                             0.025,
                             (const double (*)[3]) & indir,
                             &ekin_final,
                             (double (*)[3]) & outdir );
  print_state("stream1",&stream1);

  printf("reset stream1 state\n");
  stream1 = nctest_rand_create( 12345 );
  printf("create stream2 as copy of stream1 state\n");
  nctest_rand_t stream2 = stream1;

  print_state("stream1",&stream1);
  print_state("stream2",&stream2);

  printf("Requesting scatter (stream1)\n");
  ncrystal_samplescatter_rs( my_custom_rngfct, &stream1, sc,
                             0.025,
                             (const double (*)[3]) & indir,
                             &ekin_final,
                             (double (*)[3]) & outdir );
  print_state("stream1",&stream1);
  print_state("stream2",&stream2);

  printf("Requesting scatter (stream2)\n");
  ncrystal_samplescatter_rs( my_custom_rngfct, &stream2, sc,
                             0.025,
                             (const double (*)[3]) & indir,
                             &ekin_final,
                             (double (*)[3]) & outdir );
  print_state("stream1",&stream1);
  print_state("stream2",&stream2);

  printf("Requesting scatter (stream1)\n");
  ncrystal_samplescatter_rs( my_custom_rngfct, &stream1, sc,
                             0.025,
                             (const double (*)[3]) & indir,
                             &ekin_final,
                             (double (*)[3]) & outdir );
  print_state("stream1",&stream1);
  print_state("stream2",&stream2);

  ncrystal_unref(&sc);

  return 0;
}
