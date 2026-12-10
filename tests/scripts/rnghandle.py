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

# Tests of rng query handles (["createhandle","rng",...], ["rnghandle",...])
# and of sampling with process handles.

# NEEDS: numpy

import NCTestUtils.enable_fpe # noqa F401
import numpy as np
import NCrystalDev as NC
from NCrystalDev.misc import evaluate_query as q

def show( title, fct, *args ):
    try:
        res = fct( *args )
    except NC.NCException as e:
        res = f'{e.__class__.__name__}: {e}'
    print( f'{title}: {res}' )

def hq( *query ):
    return q( list( query ), huge_arrays = True )

m = q( [ 'createhandle', 'matcfg', 'RAWDATA', 'Al_sg225.ncmat' ] )
hs = q( [ 'createhandle', 'scatter', m ] )
ha = q( [ 'createhandle', 'absorption', m ] )

def sample( rng, n = 1000, ekin = '0.025' ):
    r = hq( 'processhandle', hs, 'sample', rng, ekin, str(n) )
    return np.concatenate( [ r['ekin'], r['mu'] ] )

r1 = q( [ 'createhandle', 'rng', '123' ] )
r2 = q( [ 'createhandle', 'rng', '123' ] )
a = sample( r1 )
print( 'same seed, same results:', np.array_equal( a, sample( r2 ) ) )
print( 'next samples differ:', not np.array_equal( a, sample( r1 ) ) )
r = hq( 'processhandle', hs, 'sample', r1, '0.025', '1000' )
print( 'sample keys:', list( r.keys() ), 'mu in [-1,1]:',
       bool( np.all( np.abs( r['mu'] ) <= 1.0 ) ), 'ekin > 0:',
       bool( np.all( r['ekin'] > 0.0 ) ) )

state = q( [ 'rnghandle', r1, 'state' ] )
a = sample( r1 )
r3 = q( [ 'createhandle', 'rng', 'state', state ] )
print( 'from state, same results:', np.array_equal( a, sample( r3 ) ) )

s2 = q( [ 'rnghandle', r2, 'state' ] )
j = q( [ 'rnghandle', r2, 'createjumped' ] )
print( 'createjumped leaves the stream unchanged:',
       q( [ 'rnghandle', r2, 'state' ] ) == s2 )
j2 = q( [ 'rnghandle', j, 'createjumped' ] )
r6 = q( [ 'createhandle', 'rng', 'state', s2 ] )
j6 = q( [ 'rnghandle', r6, 'createjumped' ] )
c = sample( j )
print( 'jumped stream differs:', not np.array_equal( c, sample( r2 ) ),
       'jumped again differs:', not np.array_equal( c, sample( j2 ) ),
       'same state, same jumped stream:', np.array_equal( c, sample( j6 ) ) )

r = hq( 'processhandle', hs, 'sampleoriented', r1, '0.025', '0', '0', '1',
        '1000' )
d = np.stack( [ r['dirx'], r['diry'], r['dirz'] ] )
print( 'sampleoriented keys:', list( r.keys() ), 'unit directions:',
       bool( np.allclose( np.sum( d*d, axis = 0 ), 1.0 ) ) )
r4 = q( [ 'createhandle', 'rng', '123' ] )
r5 = q( [ 'createhandle', 'rng', '123' ] )
o1 = hq( 'processhandle', hs, 'sampleoriented', r4, '0.025', '0', '0', '1',
         '100' )
o2 = hq( 'processhandle', hs, 'sampleoriented', r5, '0.025', '0', '0', '1',
         '100' )
print( 'sampleoriented reproducible:',
       all( np.array_equal( o1[k], o2[k] ) for k in o1 ) )
print( 'zero samples:', hq( 'processhandle', hs, 'sample', r1, '0.025',
                            '0' )['ekin'].size )

show( 'sample absorption', q, [ 'processhandle', ha, 'sample', r1, '0.025',
                                '10' ] )
show( 'bad seed', q, [ 'createhandle', 'rng', 'x' ] )
show( 'bad state', q, [ 'createhandle', 'rng', 'state', 'abc' ] )
show( 'process handle as rng', q, [ 'processhandle', hs, 'sample', hs,
                                    '0.025', '10' ] )
show( 'sample bad usage', q, [ 'processhandle', hs, 'sample', r1 ] )
show( 'rnghandle old key', q, [ 'rnghandle', r1, 'jump' ] )
show( 'rnghandle bad key', q, [ 'rnghandle', r1, 'foo' ] )
for h in ( m, hs, ha, r1, r2, r3, r4, r5, r6, j, j2, j6 ):
    q( [ 'handle', 'release', h ] )
print( 'handles left:', q( [ 'handle', 'count' ] ) )
