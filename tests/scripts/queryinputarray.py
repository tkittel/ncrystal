#!/usr/bin/env python3

################################################################################
##                                                                            ##
##  This file is part of NCrystal (see https://mctools.github.io/ncrystal/)   ##
##                                                                            ##
##  Copyright 2015-2026 NCrystal developers                                   ##
##                                                                            ##
##  Licensed under the Apache License, Version 2.0 (the "License");           ##
##  you may not use this file except in compliance with the License.          ##
##  You may obtain a copy of the License at                                   ##
##                                                                            ##
##      http://www.apache.org/licenses/LICENSE-2.0                            ##
##                                                                            ##
##  Unless required by applicable law or agreed to in writing, software       ##
##  distributed under the License is distributed on an "AS IS" BASIS,         ##
##  WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.  ##
##  See the License for the specific language governing permissions and       ##
##  limitations under the License.                                            ##
##                                                                            ##
################################################################################


# NEEDS: numpy

#Arrays of doubles passed to queries as query_arrays (here via the
#["test","inputarray"] query, which returns the size and sum of each array).

import NCTestUtils.enable_fpe # noqa F401
import NCrystalDev as NC
from NCrystalDev.misc import evaluate_query
import numpy as np

def main():
    q = evaluate_query
    a = np.linspace( 0.0, 1.0, 100001 )
    b = np.asarray( [ 0.1, 1e-300, -2.5 ] )
    r = q( [ 'test', 'inputarray' ], [ a, b, np.zeros( 0 ), a[::2] ] )
    print( 'sizes and sums:', [ ( n, float( f'{s:.10g}' ) ) for n, s in r ] )
    #Sequences and other float types are converted:
    r = q( [ 'test', 'inputarray' ], [ [ 1.0, 2.0 ], b.astype( np.float32 ) ] )
    print( 'converted:', [ ( n, float( f'{s:.6g}' ) ) for n, s in r ] )
    for query, arrays in ( ( [ 'test', 'inputarray' ], [ np.ones( ( 2, 2 ) ) ] ),
                           ( [ 'test', 'inputarray' ], [] ),
                           ( [ 'test', 'inputarray', 'x' ], [ b ] ),
                           ( [ 'version' ], [ b ] ),
                           ( [ 'test', 'inputarray', b ], None ) ):
        try:
            q( query, arrays )
        except NC.NCBadInput as e:
            print( 'BadInput:', str( e ).split( ': [' )[0] )
        else:
            raise SystemExit( 'expected BadInput' )

if __name__ == '__main__':
    main()
