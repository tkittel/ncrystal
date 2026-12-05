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

def test_compare():
    rc = sgs._relclose
    assert rc( 0.0, 0.0, 1e-3 )
    assert rc( 1.0, 1.001, 1e-3 ) and not rc( 1.0, 1.0011, 1e-3 )
    assert rc( -2.0, -2.002, 1e-3 ) and not rc( 0.0, 1e-12, 1e-3 )
    ec = sgs._eigclose
    e = ( 0.001, 0.005, 0.010 )
    #Tolerance is relative to the largest eigenvalue:
    assert ec( e, ( 0.001005, 0.005, 0.010 ), 1e-3 )
    assert not ec( e, ( 0.001, 0.005, 0.010015 ), 1e-3 )
    print( 'compare OK' )

def test_group():
    def g( vals, tol = 0.01 ):
        #Groups of values, linked within tol:
        return sgs._group_linked(
            len( vals ),
            lambda i, j : sgs._relclose( vals[i], vals[j], tol ),
            [ ( lambda i : vals[i], lambda i : abs( vals[i] ), tol ) ] )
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
    print( sgs._group_linked( 3, lambda i, j : 'aba'[i] == 'aba'[j], [],
                              cls = lambda i : 'aba'[i] ) )
    check_orders( [ 1.0, 1.008, 1.016, 2.0, 1.005, 1.02 ] )
    check_orders( [ 0.4997, 0.5, 0.5004, 0.5 ], 1e-3 )
    #Two variables (each pair linked if both are within the tolerance), split
    #at the largest gap of either:
    v = [ ( 1.0, 2.0 ), ( 1.004, 2.0 ), ( 1.004, 2.03 ), ( 1.0, 2.012 ) ]
    print( sgs._group_linked(
        len( v ),
        lambda i, j : all( sgs._relclose( a, b, 0.01 )
                           for a, b in zip( v[i], v[j] ) ),
        [ ( lambda i, k = k : v[i][k], lambda i, k = k : abs( v[i][k] ), 0.01 )
          for k in range( 2 ) ] ) )

def test_group_large():
    #Many items, which must be fast (not comparing all pairs): identical ones,
    #and ones with equal occupancies but distinct uiso values:
    n = 100000
    def run( occu, uiso ):
        v = [ ( lambda i : occu( i ), lambda i : abs( occu( i ) ), 1e-3 ),
              ( lambda i : uiso( i ), lambda i : abs( uiso( i ) ), 1e-3 ) ]
        def same( i, j ):
            return all( abs( f( i ) - f( j ) ) <= t * max( sc( i ), sc( j ) )
                        for f, sc, t in v )
        return sgs._group_linked( n, same, v )
    r = run( lambda i : 1.0, lambda i : 0.01 )
    print( f'{n} identical items: {len( set( r ) )} group' )
    r = run( lambda i : 1.0, lambda i : 0.01 * 1.0011**i )
    print( f'{n} items with distinct uiso values: {len( set( r ) )} groups' )
    assert r == list( range( n ) )

test_resolve()
test_errors()
test_compare()
test_group()
test_group_large()
