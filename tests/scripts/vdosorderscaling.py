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

#Phonon order scaling and displacement shapes in NCrystal.vdos.extractKnl, and
#the order scaling of the vdos2sab_ignorecontrib hack in NCMAT files.

import NCTestUtils.enable_fpe # noqa F401
import NCrystalDev as NC
import NCrystalDev.vdos as nc_vdos
import numpy as np

vdos = ( [0.005, 0.05], [0.1, 0.4, 1.0, 0.7, 0.2, 0.0] )
def knl( **kw ):
    return nc_vdos.extractKnl( vdos, mass_amu = 24.3, temperature = 300.0,
                               vdoslux = 1, **kw )

def same( a, b ):
    return all( np.array_equal( a[k], b[k] ) for k in ( 'alpha', 'beta', 'sab' ) )

k0 = knl()
assert k0['suggested_emax'] is not None
assert same( k0, knl( order_weights = [ ( 1, None, 1.0 ) ] ) )
assert knl( order_weights = [ ( 3, 5, 0.5 ) ] )['suggested_emax'] is None
#S is linear in the weights (on the same grid):
k1 = knl( order_weights = [ ( 1, 1, 0.2 ) ] )
khalf = knl( order_weights = [ ( 1, 1, 0.6 ) ] )
for k in ( k1, khalf ):
    assert np.array_equal( k['alpha'], k0['alpha'] )
    assert np.array_equal( k['beta'], k0['beta'] )
assert np.allclose( khalf['sab'], 0.5 * ( k0['sab'] + k1['sab'] ),
                    rtol = 1e-12, atol = 0.0 )
assert np.all( k1['sab'] <= k0['sab'] ) and np.any( k1['sab'] < k0['sab'] )
print('order_weights OK')

for bad in ( [ ( 0, 2, 0.5 ) ], [ ( 3, 2, 0.5 ) ], [ ( 1, 3, -1.0 ) ],
             [ ( 1, 3, 0.5 ), ( 3, None, 0.0 ) ] ):
    try:
        knl( order_weights = bad )
    except NC.NCBadInput as e:
        print(f'order_weights={bad}: BadInput "{e}"')
    else:
        raise SystemExit(f'no error for order_weights={bad}')

assert same( k0, knl( displacement_shapes = [ ( 1.0, ( 2.0, 2.0, 2.0 ) ) ] ) )
shapes = [ ( 2.0, ( 1.0, 1.0, 3.0 ) ), ( 1.0, ( 0.7, 1.0, 1.3 ) ) ]
ka = knl( displacement_shapes = shapes )
assert not np.array_equal( ka['sab'], k0['sab'] )
#Only weight ratios and eigenvalue ratios matter:
assert same( ka, knl( displacement_shapes = [ ( 6.0, ( 2.0, 2.0, 6.0 ) ),
                                              ( 3.0, ( 1.4, 2.0, 2.6 ) ) ] ) )
print('displacement_shapes OK')

def ncmat( hack ):
    h = f'@CUSTOM_UNOFFICIALHACKS\n  {hack}\n' if hack else ''
    return ( 'NCMAT v7\n@STATEOFMATTER\n  solid\n@DENSITY\n  1.0 g_per_cm3\n'
             '@DYNINFO\n  element Al\n  fraction 1\n  type vdos\n'
             '  vdos_egrid 0.005 0.05\n  vdos_density 0.1 0.4 1.0 0.7 0.2 0\n'
             + h )
energies = np.geomspace( 1e-4, 1.0, 5 )
xs = {}
#(vdosignore.py covers the hack without the coherent/incoherent keyword):
for i, hack in enumerate( ( None, 'vdos2sab_ignorecontrib 1 coherent',
                            'vdos2sab_ignorecontrib 1 2 incoherent' ) ):
    fn = f'vdosorderscaling_{i}.ncmat'
    NC.registerInMemoryFileData( fn, ncmat( hack ) )
    xs[hack] = NC.createScatter( f'{fn};comp=inelas' ).crossSectionIsotropic( energies )
for hack, v in xs.items():
    if hack:
        r = v / xs[None]
        assert np.all( r < 1.0 )
        print( f'{hack}: xs ratio', ' '.join( f'{e:.4f}' for e in r ) )
