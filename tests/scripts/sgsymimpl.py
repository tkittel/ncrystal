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
    g = sgs._group_indices
    def close( a, b ):
        return sgs._relclose( a, b, 0.01 )
    #A chain 1.0, 1.008, 1.016: the third is compared with the
    #representative (1.0) only, so it starts a new group:
    print( g( [ 1.0, 1.008, 1.016, 2.0, 1.005, 1.02 ], close ) )
    print( g( [], close ) )
    print( g( [ 'a', 'b', 'a' ], lambda a, b : a == b ) )

test_resolve()
test_errors()
test_compare()
test_group()
