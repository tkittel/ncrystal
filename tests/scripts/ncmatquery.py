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

# Tests of the ["ncmat",...] queries for writing NCMAT text (cf.
# NCNCMATUtils.hh): role compositions, labels and element fractions.

import NCTestUtils.enable_fpe # noqa F401
from NCTestUtils.common import ensure_error
from NCrystalDev._fmt import _hexdoubles
from NCrystalDev.exceptions import NCBadInput
from NCrystalDev.misc import evaluate_query

def atomcomposition( text ):
    r = evaluate_query( [ 'ncmat', 'atomcomposition', 'RAWDATA', text ] )
    print( f'atomcomposition {text!r}: {r}' )

def labels( *roles, rtol = 1e-13 ):
    r = evaluate_query( [ 'ncmat', 'labels', repr( rtol ), *roles ] )
    print( f'labels {list(roles)}: {r}' )

def elementfractions( counts, occus, rtol = 1e-13 ):
    r = evaluate_query( [ 'ncmat', 'elementfractions', repr( rtol ),
                          _hexdoubles( counts ), _hexdoubles( occus ) ] )
    print( f'elementfractions {counts} {occus}:' )
    for e in r:
        print( f'  {e}' )

def main():
    print( evaluate_query( [ 'ncmat', 'list' ] ) )

    for t in ( 'Al', '0.2 Al 0.8 Cr', 'X is 0.2 Al 0.8 Cr', '0.5 H2 0.5 D',
               '0.25 Al .25 Cr 0.5 Al' ):
        atomcomposition( t )

    labels( 'Al' )
    labels( 'Al', 'O', 'Al' )
    labels( '0.2 Al 0.8 Cr', 'Al' )
    labels( repr( 1/3 ) + ' Al ' + repr( 2/3 ) + ' Cr' )
    labels( repr( 1/3 ) + ' Al ' + repr( 2/3 ) + ' Cr', rtol = 1e-3 )

    elementfractions( [ 2, 1 ], [ 1.0, 1.0 ] )
    elementfractions( [ 1, 1 ], [ 0.9, 1.0 ] )
    elementfractions( [ 1, 2, 3 ], [ 0.7, 0.123, 1.0 ] )
    elementfractions( [ 1, 1000 ], [ 1.0, 1.0 ] )
    elementfractions( [ 1, 1 ], [ 0.1234567891, 1.0 ], rtol = 1e-6 )

    #Errors:
    def err( *q ):
        print( f'error for {list(q)}:' )
        with ensure_error( NCBadInput ):
            evaluate_query( list( q ) )

    err( 'ncmat', 'list', 'x' )
    err( 'ncmat', 'foo' )
    err( 'ncmat', 'atomcomposition', 'Al' )
    err( 'ncmat', 'atomcomposition', 'RAWDATA', 'Al5' )
    err( 'ncmat', 'atomcomposition', 'RAWDATA', 'Al013' )
    err( 'ncmat', 'atomcomposition', 'RAWDATA', '0_5 Al 0.5 Cr' )
    err( 'ncmat', 'atomcomposition', 'RAWDATA', '0.5 Al 0.4 Cr' )
    err( 'ncmat', 'labels', '1e-13' )
    err( 'ncmat', 'labels', '1e-2', 'Al' )
    err( 'ncmat', 'labels', '1e-13', 'X is Al' )
    err( 'ncmat', 'elementfractions', '1e-13', _hexdoubles( [ 1 ] ),
         _hexdoubles( [ 1.0, 1.0 ] ) )
    err( 'ncmat', 'elementfractions', '1e-13', _hexdoubles( [ 1.5 ] ),
         _hexdoubles( [ 1.0 ] ) )
    err( 'ncmat', 'elementfractions', '1e-13', _hexdoubles( [ 1 ] ),
         _hexdoubles( [ 0.0 ] ) )

if __name__ == '__main__':
    main()
