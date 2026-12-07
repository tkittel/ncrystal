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


# Unit tests of helpers in _spglibrefine which do not need spglib.

import NCTestUtils.enable_fpe # noqa F401
import random
import NCrystalDev._spglibrefine as sr
from NCrystalDev._sgsymimpl import _unit_cell_point_distsq

def test_nearest_distsq():
    #The grid search (for 64 points or more) must give exactly the result of
    #a full scan, for query points near and far from the points, also near
    #and beyond the cell boundaries:
    rng = random.Random( 1234 )
    for n in ( 1, 10, 63, 64, 65, 200, 1000 ):
        pts = [ tuple( rng.random() for _ in range( 3 ) ) for _ in range( n ) ]
        fct = sr._nearest_distsq_fn( pts )
        queries = [ tuple( rng.uniform( -1.5, 2.5 ) for _ in range( 3 ) )
                    for _ in range( 200 ) ]
        for scale in ( 0.0, 1e-9, 1e-3, 0.02, 0.1, 0.3 ):
            for q in pts[:20]:
                queries.append( tuple( x + rng.uniform( -scale, scale ) + k
                                       for x, k in zip( q, ( -1, 0, 2 ) ) ) )
        queries += [ ( 0.0, 0.0, 0.0 ), ( 1.0, 1.0, 1.0 ),
                     ( 0.999999999, 1e-12, -1e-12 ) ]
        for q in queries:
            ref = min( _unit_cell_point_distsq( q, p ) for p in pts )
            assert fct( q ) == ref, ( n, q )
        print( f'{n} points: nearest squared distances of {len(queries)}'
               ' query points as by a full scan' )

def test_reldiff_atompos():
    #Largest distance between the positions of two structures (with the
    #best common shift), as by brute force:
    import math
    rng = random.Random( 4321 )
    def ref( c1, c2 ):
        types = sorted( set( c1[2] ) )
        pos = { t: tuple( [ p for p, i in zip( c[1], c[2] ) if i == t ]
                          for c in ( c1, c2 ) ) for t in types }
        l1r, l2r = min( pos.values(), key = lambda ll : len( ll[0] ) )
        best = None
        for q in l2r:
            shift = [ b - a for a, b in zip( l1r[0], q ) ]
            worst = max( min( _unit_cell_point_distsq(
                [ x + s for x, s in zip( p1, shift ) ], p2 ) for p2 in l2 )
                         for l1, l2 in pos.values() for p1 in l1 )
            best = worst if best is None else min( best, worst )
        return math.sqrt( best )
    for ntypes, nper in ( ( 1, 10 ), ( 1, 80 ), ( 2, 70 ) ):
        types = [ t for t in range( ntypes ) for _ in range( nper ) ]
        p1 = [ [ rng.random() for _ in range( 3 ) ] for _ in types ]
        shift = [ rng.random() for _ in range( 3 ) ]
        p2 = [ [ x + s + rng.uniform( -1e-3, 1e-3 ) for x, s in zip( p, shift ) ]
               for p in p1 ]
        #(reordered):
        order = list( range( len( types ) ) )
        rng.shuffle( order )
        c1 = ( "lattice", p1, types )
        c2 = ( "lattice", [ p2[i] for i in order ],
               [ types[i] for i in order ] )
        d = sr._reldiff_atompos( c1, c2 )
        assert d == ref( c1, c2 )
        print( f'{len(types)} atoms of {ntypes} types: largest distance'
               f' {d:.4f} as by brute force' )
    assert sr._reldiff_atompos( ( "lattice", [ [0,0,0] ], [1] ),
                                ( "lattice", [ [0,0,0] ], [2] ) ) is None

def main():
    test_nearest_distsq()
    test_reldiff_atompos()

if __name__ == '__main__':
    main()
