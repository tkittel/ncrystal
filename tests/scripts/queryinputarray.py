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

#Input arrays of JSON queries (numpy arrays in NCrystal.misc.evaluate_query):
#passed exactly, used once only, and always discarded after the query.

import NCTestUtils.enable_fpe # noqa F401
import NCrystalDev as NC
from NCrystalDev.misc import evaluate_query
import numpy as np
from NCrystalDev._chooks import _get_raw_cfcts

def q( *args ):
    return evaluate_query( list( args ) )

def main():
    a = np.linspace( 0.0, 1.0, 100001 )
    b = np.asarray( [ 0.1, 1e-300, -2.5 ] )
    r = q( 'test', 'inputarray', a, b, np.zeros( 0 ), a[::2] )
    print( 'sizes and sums:', [ ( n, float( f'{s:.10g}' ) ) for n, s in r ] )
    for bad in ( a.astype( np.float32 ), np.ones( ( 2, 2 ) ), [ 1.0, 2.0 ] ):
        try:
            q( 'test', 'inputarray', bad )
        except NC.NCBadInput as e:
            print( 'BadInput:', e )
        else:
            raise SystemExit( 'expected BadInput' )
    #Placeholders are used once only, and discarded also after failed queries:
    rawfct = _get_raw_cfcts()
    p1, p2, p3 = rawfct['jsonquery_inputarrays']( [ b, b, b ] )
    p3bad = p3.replace( '::3', '::4' )
    print( 'placeholder:', p1.split( '::' )[0] + '::<key>::'
           + p1.split( '::' )[-1] )
    print( 'first use:', q( 'test', 'inputarray', p1 ) )
    for args in ( ( 'test', 'inputarray', p1 ),
                  ( 'test', 'nosuchtest', p2 ),
                  ( 'test', 'inputarray', p2 ),
                  ( 'test', 'inputarray', p3bad ) ):
        try:
            q( *args )
        except NC.NCBadInput as e:
            print( 'BadInput:', str( e ).replace( p1, '<p1>' )
                   .replace( p2, '<p2>' ).replace( p3bad, '<p3 with size 4>' ) )
        else:
            raise SystemExit( 'expected BadInput' )

if __name__ == '__main__':
    main()
