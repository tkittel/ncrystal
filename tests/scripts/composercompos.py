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

# Test the composition and fraction texts written by NCMATComposer (via the
# ["ncmat",...] queries): the accepted forms of set_composition, the rejected
# names and numbers, and the @DYNINFO fractions (exact up to denominator 1000).

import NCTestUtils.enable_fpe # noqa F401
import NCrystalDev as NC
from NCTestUtils.common import ensure_error

def show_lines( data, *sections ):
    #Print the lines of the given sections of NCMAT text:
    cur = None
    for ll in data.splitlines():
        if ll.startswith( '@' ):
            cur = ll.strip()
            continue
        if cur in sections and ll.strip():
            print( f'  {cur} {ll.strip()}' )

def test_compositions():
    print( 'set_composition forms:' )
    forms = [ ( 'A', ( 'Al', ) ),
              ( 'A', ( '0.2 Al 0.8 Cr', ) ),
              ( 'A', ( [ 0.2, 'Al', 0.8, 'Cr' ], ) ),
              ( 'A', ( [ ( 0.2, 'Al' ), ( 0.8, 'Cr' ) ], ) ),
              ( 'A', ( 0.2, 'Al', 0.8, 'Cr' ) ),
              ( 'A', ( '0.2', 'Al', '0.8', 'Cr' ) ),
              ( 'A is 0.25 Al 0.25 Cr 0.5 Al', () ),
              ( 'A', ( '0.5 H2 0.5 D', ) ) ]
    for lbl, compos in forms:
        c = NC.NCMATComposer()
        c.set_composition( lbl, *compos )
        c.set_dyninfo_debyetemp( 'A', 300.0 )
        c.set_density( 1.0, 'g/cm3' )
        data = c.create_ncmat()
        print( f'  {lbl!r} {compos!r}: '
               + ' | '.join( ll.strip() for ll in data.splitlines()
                             if ' is ' in ll or 'element' in ll ) )
    print( 'rejected compositions:' )
    for lbl, compos in [ ( 'A', ( 'Al5', ) ),
                         ( 'A', ( 'Al013', ) ),
                         ( 'A', ( 'Al301', ) ),
                         ( 'A', ( '0_5 Al 0.5 Cr', ) ),
                         ( 'A', ( '0_5', 'Al', '0.5', 'Cr' ) ),
                         ( 'A', ( '0.5 Al 0.4 Cr', ) ),
                         ( 'A', ( 'X is Al', ) ),
                         ( 'A is Al', ( 'Cr', ) ),
                         ( 'A', () ) ]:
        print( f'  {lbl!r} {compos!r}:' )
        with ensure_error( NC.NCBadInput ):
            NC.NCMATComposer().set_composition( lbl, *compos )

def crystal( nper, occus, compositions = None ):
    #Crystal with nper[i] atoms of role i, of occupancy occus[i]:
    c = NC.NCMATComposer()
    c.set_cellsg( a = 10.0, b = 11.0, c = 12.0, alpha = 90, beta = 90,
                  gamma = 90, spacegroup = 1 )
    pos = []
    k = 0
    for i, ( n, occu ) in enumerate( zip( nper, occus ) ):
        lbl = f'r{i}'
        c.set_composition( lbl, ( compositions or {} ).get( lbl, 'Al' ) )
        c.set_dyninfo_debyetemp( lbl, 300.0 )
        for _ in range( n ):
            pos.append( ( lbl, ( k % 10 ) / 10, ( ( k // 10 ) % 10 ) / 10,
                          ( k // 100 ) / 10, occu ) )
            k += 1
    c.set_atompos( pos )
    c.allow_lower_symmetry()#(the grid of positions has a higher symmetry)
    return c

def test_fractions( nper, occus, compositions = None ):
    print( f'crystal with counts {nper} and occupancies {occus}:' )
    data = crystal( nper, occus, compositions ).create_ncmat()
    show_lines( data, '@ATOMDB', '@ATOMOCCUPANCIES' )
    for ll in data.splitlines():
        if ll.strip().startswith( 'fraction' ):
            print( f'  @DYNINFO {ll.strip()}' )
    NC.directLoad( data, cfg_params = 'dcutoff=5', doScatter = False,
                   doAbsorption = False )

def main():
    test_compositions()
    test_fractions( [ 2, 1 ], [ 1.0, 1.0 ] )
    test_fractions( [ 1, 1 ], [ 0.9, 1.0 ],
                    { 'r0' : '0.2 Al 0.8 Cr', 'r1' : 'Cr' } )
    test_fractions( [ 1, 1 ], [ 1 / 37, 1 / 27 ] )
    test_fractions( [ 1, 1, 1 ], [ 1 / 37, 1 / 38, 1 / 39 ] )
    test_fractions( [ 1, 2, 3 ], [ 0.7, 0.123, 1.0 ] )

if __name__ == '__main__':
    main()
