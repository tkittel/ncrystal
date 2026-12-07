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

# Unit tests of the tolerance helpers in _sgsymimpl.

import NCTestUtils.enable_fpe # noqa F401
from NCTestUtils.common import ensure_error
import itertools
import NCrystalDev._sgsymimpl as sgs
from NCrystalDev.exceptions import NCBadInput
from NCrystalDev.misc import evaluate_query

def show( **kw ):
    r = sgs._resolve_tolerances( **kw )
    print( f'{kw!r:50} -> ' + ', '.join( f'{k}={v:g}'
                                         for k, v in sorted( r.items() ) ) )
    return r

def test_resolve():
    #Defaults and checks are those of the cif.tol_* cfg variables:
    d = show()
    assert d['symprec'] == 0.01
    assert d['uij'] == d['occu'] == 0.001
    d = show( tol_symprec = 0.003 )
    assert d['symprec'] == 0.003 and d['uij'] == 0.001
    d = show( tol_uij = 0.02, tol_occu = 0.03 )
    assert d['symprec'] == 0.01 and d['uij'] == 0.02 and d['occu'] == 0.03
    #Strings, also with units:
    d = show( tol_symprec = '0.002nm', tol_uij = '1e-4' )
    assert abs( d['symprec'] - 0.02 ) < 1e-15 and d['uij'] == 1e-4

def test_errors():
    for kw in ( { 'tol_uij': 0 }, { 'tol_uij': -1e-3 }, { 'tol_uij': 1.0 },
                { 'tol_occu': 0.0501 }, { 'tol_uij': 0.06 },
                { 'tol_symprec': 0.51 }, { 'tol_uij': float('nan') },
                { 'tol_uij': 'abc' }, { 'tol_uij': True },
                { 'tol_symprec': 0.0 }, { 'tol_symprec': float('inf') },
                { 'tol_symprec': '1K' }, { 'tol_uij': 2.0 },
                { 'tol_occu': -0.1 }, { 'tol_occu': '' } ):
        print( f'{kw!r:50} -> ', end = '' )
        with ensure_error( NCBadInput, None ):
            sgs._resolve_tolerances( **kw )
    #The underlying query takes values as "_"+VALUE (empty for the default):
    from NCrystalDev.misc import evaluate_query
    for args in ( [ '_0.02', '', '' ], [ '0.02', '', '' ] ):
        q = [ 'cif', 'tolerances', 'RAWMODE', *args ]
        print( f'{args!r:50} -> ', end = '' )
        try:
            print( evaluate_query( q ) )
        except NCBadInput as e:
            print( f'NCBadInput({str(e)!r})' )
    #Any real number type is accepted:
    import fractions
    show( tol_uij = fractions.Fraction( 1, 100 ) )
    #The largest values:
    show( tol_symprec = 0.5, tol_uij = 0.05, tol_occu = 0.05 )

def test_group():
    def lg( classes, *variables ):
        return sgs._linked_groups(
            classes, [ ( v, [ abs( x ) for x in v ], tol )
                       for v, tol in variables ] )
    def g( vals, tol = 0.01 ):
        #Groups of values, linked within tol:
        return lg( [ 0 ] * len( vals ), ( vals, tol ) )
    def check_orders( vals, tol = 0.01 ):
        #Same groups (as values) for all orders of vals:
        def groups( v ):
            r = g( v, tol )
            return sorted( tuple( sorted( x for x, ig in zip( v, r )
                                          if ig == k ) )
                           for k in set( r ) )
        ref = groups( vals )
        orders = list( itertools.permutations( vals ) )
        n = sum( groups( list( o ) ) == ref for o in orders )
        print( f'  {ref}: same for {n} of {len( orders )} orders' )
        assert n == len( orders )
    #A chain 1.0, 1.008, 1.016 (each within the tolerance of the next) is split
    #at the largest relative gap (1.0 to 1.008):
    print( g( [ 1.0, 1.008, 1.016 ] ) )
    print( g( [ 1.0, 1.008, 1.016, 2.0, 1.005, 1.02 ] ) )
    print( g( [ 1.0, 1.009, 1.0095 ] ) )
    print( g( [ 1.0, 1.0, 1.0 ] ) )
    print( g( [] ) )
    print( lg( 'aba' ) )
    check_orders( [ 1.0, 1.008, 1.016, 2.0, 1.005, 1.02 ] )
    check_orders( [ 0.4997, 0.5, 0.5004, 0.5 ], 1e-3 )
    #Equal values with different scales (which scale is used for the gap to
    #the neighbour must not depend on the order):
    items = [ ( 0.99, 0.0, 100.01 ), ( 1.02, 0.633, 101.68 ),
              ( 1.01, 0.0, 100.23 ), ( 1.0, 0.185, 107.36 ),
              ( 1.02, 8.724, 100.78 ) ]
    def tiegroups( o ):
        r = sgs._linked_groups(
            [ 0 ] * len( o ),
            [ ( [ x for x, _, _ in o ], [ s for _, s, _ in o ], 0.01 ),
              ( [ y for _, _, y in o ], [ y for _, _, y in o ], 0.01 ) ] )
        return sorted( tuple( sorted( o[i] for i in range( len( o ) )
                                      if r[i] == k ) ) for k in set( r ) )
    ref = tiegroups( items )
    orders = list( itertools.permutations( items ) )
    n = sum( tiegroups( list( o ) ) == ref for o in orders )
    print( f'  {ref}: same for {n} of {len( orders )} orders' )
    assert n == len( orders )
    #A pair out of the tolerance (by rounding) whose items are both linked to
    #a third is split:
    r = sgs._linked_groups( [ 0 ] * 3, [ ( [ -1.0, -0.95, -0.95 ],
                                           [ 1.0, 1.0, 10.0 ], 0.05 ) ] )
    print( f'  -1.0, -0.95, -0.95 (scales 1, 1, 10, tol 0.05): {r}' )
    assert r == [ 0, 1, 1 ]
    #Two variables (each pair linked if both are within the tolerance), split
    #at the largest gap of either:
    v = [ ( 1.0, 2.0 ), ( 1.004, 2.0 ), ( 1.004, 2.03 ), ( 1.0, 2.012 ) ]
    print( lg( [ 0 ] * 4, ( [ x for x, _ in v ], 0.01 ),
               ( [ y for _, y in v ], 0.01 ) ) )
    #A variable in which all items agree is never split at, even if its
    #largest gap (here 1.0 to 1.009) is larger than that of the variable in
    #which they do not (2.0, 2.012, 2.03):
    print( lg( [ 0 ] * 3, ( [ 1.0, 1.009, 1.009 ], 0.01 ),
               ( [ 2.0, 2.012, 2.03 ], 0.01 ) ) )
    #Absent values (None), for all items of a class:
    print( sgs._linked_groups( 'aabb', [ ( [ 1.0, 1.001, None, None ],
                                           [ 1.0, 1.001, None, None ],
                                           0.01 ) ] ) )
    #Scales which do not follow the values (as for tensor eigenvalues): the
    #last agrees with both others by its own scale, but those do not agree
    #with each other:
    print( sgs._linked_groups( [ 0 ] * 3, [ ( [ 1.0, 1.5, 2.0 ],
                                              [ 0.1, 0.1, 20.0 ], 0.1 ) ] ) )
    for bad in ( [ 'util', 'linkedgroups' ],
                 [ 'util', 'linkedgroups', '0' * 16, '0.1' ],
                 [ 'util', 'linkedgroups', '0' * 16, 'nan', '0' * 16, '0' * 16 ],
                 [ 'util', 'linkedgroups', '0' * 16, '1', '0' * 32, '0' * 16 ],
                 [ 'util', 'linkedgroups', '000000000000e03f' ],
                 [ 'util', 'linkedgroups', '0' * 16, '1',
                   '000000000000f07f', '0' * 16 ] ):
        try:
            evaluate_query( bad )
        except NCBadInput as e:
            print( f'NCBadInput: {e}' )
        else:
            raise SystemExit( 'did not fail' )

def test_group_large():
    #Many items, which must be fast (not comparing all pairs): identical ones,
    #ones with equal occupancies but distinct uiso values, and ones in a
    #single group with values spread over most of the tolerance:
    n = 100000
    def run( occu, uiso ):
        return sgs._linked_groups( [ 0 ] * n,
                                   [ ( v, v, 1e-3 ) for v in ( occu, uiso ) ] )
    r = run( [ 1.0 ] * n, [ 0.01 ] * n )
    print( f'{n} identical items: {len( set( r ) )} group' )
    r = run( [ 1.0 ] * n, [ 0.01 * 1.0011**i for i in range( n ) ] )
    print( f'{n} items with distinct uiso values: {len( set( r ) )} groups' )
    assert r == list( range( n ) )
    r = run( [ 1.0 ] * n, [ 0.01 * ( 1.0 + 0.9995e-3 * i / n )
                            for i in range( n ) ] )
    print( f'{n} items within the tolerance: {len( set( r ) )} group' )
    #The same with one item out of the tolerance, and in two clusters of
    #occupancies:
    w = [ 0.01 * ( 1.0 + 0.9995e-3 * i / n ) for i in range( n ) ]
    r = run( [ 1.0 ] * n, w[:-1] + [ 0.02 ] )
    print( f'{n} items, one out of the tolerance: {len( set( r ) )} groups' )
    r = run( [ 1.0 ] * ( n // 2 ) + [ 0.5 ] * ( n // 2 ), w )
    print( f'{n} items in two clusters: {len( set( r ) )} groups' )
    #A chain of uiso values each linked to the next, split off one value at a
    #time:
    r = run( [ 1.0 ] * n, [ ( 10 + 0.01 * ( i % 9000 ) ) / 79
                            for i in range( n ) ] )
    print( f'{n} items in a chain: {len( set( r ) )} groups' )

test_resolve()
test_errors()
test_group()
test_group_large()
