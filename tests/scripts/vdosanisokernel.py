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

#Inelastic cross sections with anisotropic displacements (uij): nearly
#isotropic uij must reproduce the isotropic result, while strongly anisotropic
#uij change it, mostly at thermal energies and not at all in the free-atom
#limit. Covers VDOS and VDOSDebye, and grouped VDOSDebye treatment (which
#isotropic entries get, and anisotropic ones must not).

import NCTestUtils.enable_fpe # noqa F401
import NCrystalDev as NC
from NCrystalDev.msg import MsgCtrl
import numpy as np
import re

def material( name, uij, dyn ):
    u = f' uij {uij}' if uij else ''
    NC.registerInMemoryFileData( name, f"""NCMAT v8
@CELL
  lengths 3.2 3.2 5.2
  angles 90 90 120
@SPACEGROUP
  194
@ATOMSITES
  Mg 1/3 2/3 1/4{u}
@DYNINFO
  element Mg
  fraction 1
{dyn}""" )

dyns = { 'vdosdebye' : '  type vdosdebye\n  debye_temp 300\n',
         'vdos' : ( '  type vdos\n  vdos_egrid 0.005 0.05\n'
                    '  vdos_density 0.1 0.4 1.0 0.7 0.2 0\n' ) }
energies = np.geomspace( 1e-5, 5.0, 9 )
xs_ani = {}
for dname, dyn in dyns.items():
    material( f'iso_{dname}.ncmat', None, dyn )
    material( f'near_{dname}.ncmat', '0.01 0.01 0.010001 0.005 0 0', dyn )
    material( f'ani_{dname}.ncmat', '0.01 0.01 0.02 0.005 0 0', dyn )
    for lux in ( 3, 103 ):
        xs = {}
        for k in ( 'iso', 'near', 'ani' ):
            sc = NC.createScatter( f'{k}_{dname}.ncmat;comp=inelas;'
                                   f'vdoslux={lux}' )
            xs[k] = sc.crossSectionIsotropic( energies )
        xs_ani[dname,lux] = xs['ani']
        dnear = np.max( np.abs( xs['near'] / xs['iso'] - 1 ) )
        ratio = xs['ani'] / xs['iso']
        grouped = ( dname == 'vdosdebye' and lux == 3 )
        #(grouped isotropic VDOSDebye has an approximation of its own, and
        #the sum over directions is within the accuracy of the vdoslux level):
        assert dnear < ( 2e-3 if grouped else 5e-4 ), dnear
        assert abs( ratio[-1] - 1 ) < ( 2e-3 if grouped else 1e-3 )
        assert ratio.min() < 0.99
        print( f'{dname} vdoslux={lux}: anisotropic/isotropic xs:',
               ' '.join( f'{r:.3f}' for r in ratio ) )

#VDOSDebye: each principal axis has its own Debye spectrum (softer along the
#axis of the largest displacements), which dominates for cold neutrons at
#low temperatures:
for lux in ( 1, 101 ):
    cfg = f'comp=inelas;vdoslux={lux};temp=20K'
    xi = NC.createScatter( f'iso_vdosdebye.ncmat;{cfg}' ).crossSectionIsotropic( 1e-4 )
    xa = NC.createScatter( f'ani_vdosdebye.ncmat;{cfg}' ).crossSectionIsotropic( 1e-4 )
    assert 1.2 < xa / xi < 1.45, xa / xi
    print( f'vdosdebye vdoslux={lux} at 20K: anisotropic/isotropic xs'
           f' at 0.1meV: {xa/xi:.2f}' )

#The grouped treatment of VDOSDebye entries (vdoslux 0-5) agrees with phonon
#expansions per entry (vdoslux 100-105), also for many anisotropic entries
#of the same mass (at vdoslux 3, where these tensors are not taken as
#isotropic):
def manysites( n ):
    def lbl( i ):
        return 'X' if i == 0 else f'X{i}'
    def f( i, k ):
        return ( 0.6180339887 * ( 3 * i + k + 1 ) ) % 1.0
    ll = [ 'NCMAT v8', '@CELL', '  lengths 10 11 12', '  angles 90 90 90',
           '@SPACEGROUP', '  1', '@ATOMDB' ]
    ll += [ f'  {lbl(i)} is C' for i in range(n) ]
    ll += [ '@ATOMSITES' ]
    for i in range(n):
        u = [ 0.004 + 0.008 * f( i, k ) for k in range(3) ]
        ll.append( f'  {lbl(i)} {f(i,0):.5f} {f(i,1):.5f} {f(i,2):.5f}'
                   f' uij {u[0]:.5f} {u[1]:.5f} {u[2]:.5f} 0 0 0' )
    for i in range(n):
        ll += [ '@DYNINFO', f'  element {lbl(i)}', f'  fraction 1/{n}',
                '  type vdosdebye',
                f'  debye_temp {300+500*((0.4142135624*(i+1))%1.0):.1f}' ]
    return '\n'.join( ll ) + '\n'
NC.registerInMemoryFileData( 'many_vdosdebye.ncmat', manysites( 8 ) )
xg, xu = ( NC.createScatter( f'many_vdosdebye.ncmat;comp=inelas;vdoslux={lux}' )
           .crossSectionIsotropic( energies ) for lux in ( 3, 103 ) )
for descr, dev in ( ( 'one entry', xs_ani['vdosdebye',3]
                      / xs_ani['vdosdebye',103] ),
                    ( '8 entries', xg / xu ) ):
    assert np.max( np.abs( dev - 1 ) ) < 1e-2, dev
    print( f'vdosdebye ({descr}): grouped and separate cross sections agree'
           ' within 1%' )

#Light atoms, for which the multi-phonon part of the grouped treatment relies
#on a fitted correction (without it the deviations are 1%, 5% and 1.5%
#here). The shapes are not those the correction was fitted to:
def hydrogen( name, uij ):
    NC.registerInMemoryFileData( name, f"""NCMAT v8
@CELL
  lengths 3.2 3.2 5.2
  angles 90 90 120
@SPACEGROUP
  194
@ATOMSITES
  H 1/3 2/3 1/4 uij {uij}
@DYNINFO
  element H
  fraction 1
  type vdosdebye
  debye_temp 1200
""" )
energies_h = np.geomspace( 1e-4, 3.0, 30 )
for i, ( uij, tol ) in enumerate( ( ( '0.01 0.01 0.015 0.005 0 0', 0.5 ),
                                    ( '0.01 0.01 0.03 0.005 0 0', 2.0 ),
                                    ( '0.02 0.02 0.01 0.01 0 0', 0.8 ) ) ):
    hydrogen( f'h{i}_vdosdebye.ncmat', uij )
    xg, xu = ( NC.createScatter( f'h{i}_vdosdebye.ncmat;comp=inelas;'
                                 f'vdoslux={lux}' )
               .crossSectionIsotropic( energies_h ) for lux in ( 3, 103 ) )
    assert np.max( np.abs( xg / xu - 1 ) ) < 0.01 * tol, xg / xu
    print( f'vdosdebye (hydrogen, uij {uij}): grouped and separate cross'
           f' sections agree within {tol}%' )

#Displacements more anisotropic than the spectrum allows (here at 20K) give a
#warning, and a kernel with the anisotropy that the spectrum allows:
def xs_and_warnings( cfgstr ):
    with MsgCtrl( spy = 'warning', block = 'warning' ) as mc:
        xs = NC.createScatter( cfgstr ).crossSectionIsotropic( energies )
    return xs, [ msg for msg, _ in mc.warnings ]
pattern = r'is ([0-9.]+) times the smallest instead of ([0-9.]+)$'
res = []
for ratio in ( 4, 10 ):
    material( f'ani{ratio}_vdos.ncmat', f'0.01 0.01 {0.01*ratio:g} 0.005 0 0',
              dyns['vdos'] )
    xs, w = xs_and_warnings( f'ani{ratio}_vdos.ncmat;comp=inelas;vdoslux=1;'
                             'temp=20K' )
    assert len( w ) == 1
    m = re.search( pattern, w[0] )
    assert m and float( m.group( 2 ) ) == ratio
    res.append( ( xs, float( m.group( 1 ) ) ) )
    print( f'vdos at 20K, uzz/uxx={ratio}:', w[0].replace( m.group( 1 ), 'X' ) )
assert 2.3 < res[0][1] < 2.45 and abs( res[0][1] - res[1][1] ) < 0.011
assert np.allclose( res[0][0], res[1][0], rtol = 1e-6, atol = 0.0 )
assert not xs_and_warnings( 'ani4_vdos.ncmat;comp=inelas;vdoslux=1' )[1]
print( 'vdos, uzz/uxx=4: no warning at room temperature' )

#Anisotropic displacements are not supported with legacy vdoslux values:
try:
    NC.createScatter( 'ani_vdos.ncmat;comp=inelas;vdoslux=1003' )
except NC.NCBadInput as e:
    print( 'Legacy vdoslux:', e )

#DynamicInfo.extract_custom_knl gives the kernels of the library:
def kernel_arrays( k ):
    return [ np.asarray( k[e] ) for e in ( 'alpha', 'beta', 'sab' ) ]
for dname in dyns:
    lux = 3
    info_ani = NC.createInfo( f'ani_{dname}.ncmat' )
    info_iso = NC.createInfo( f'iso_{dname}.ncmat' )
    di_ani, di_iso = info_ani.dyninfos[0], info_iso.dyninfos[0]
    sites = info_ani.atominfos[0].sites
    assert len( sites ) == 1 and len( sites[0]['uij_eigenvalues'] ) == 3
    assert info_iso.atominfos[0].sites[0]['uij_eigenvalues'] is None
    k_ani = di_ani.extract_custom_knl( vdoslux = lux )
    for a, b in zip( kernel_arrays( k_ani ),
                     kernel_arrays( di_ani.loadKernel( vdoslux = lux ) ) ):
        assert np.array_equal( a, b )
    k_iso = di_iso.extract_custom_knl( vdoslux = lux )
    assert not all( np.array_equal( a, b ) for a, b in
                    zip( kernel_arrays( k_ani ), kernel_arrays( k_iso ) ) )
    if dname == 'vdosdebye':
        #Axes: softer (lower Debye temperature) along the larger displacements:
        axes = info_ani._query( 'debyeaxes' )['0']
        assert len( axes ) == 2 and axes[0][1] < 300.0 < axes[1][1]
        assert abs( axes[0][0] - 1 / 3 ) < 1e-12 and abs( axes[1][0] - 2 / 3 ) < 1e-12
        assert len( info_iso._query( 'debyeaxes' ) ) == 0
        assert len( di_ani.vdosData()[1] ) > len( di_iso.vdosData()[1] )
print( 'extract_custom_knl with site shapes OK' )

#Phonon order scale factors and a maximum energy give the same kernel as the
#free-standing extractKnl for an entry without displacement tensors:
info = NC.createInfo( 'iso_vdos.ncmat' )
di = info.dyninfos[0]
w = [ ( 2, 4, 0.5 ) ]
k1 = di.extract_custom_knl( order_weights = w, target_emax = 2.0 )
k2 = NC.vdos.extractKnl( di, di.atomData.averageMassAMU(), di.temperature,
                         scatxs = di.atomData.scatteringXS(),
                         order_weights = w, target_emax = 2.0 )
assert all( np.array_equal( a, b ) for a, b in
            zip( kernel_arrays( k1 ), kernel_arrays( k2 ) ) )
assert k1['suggested_emax'] is None and k2['suggested_emax'] is None
print( 'extract_custom_knl with order weights OK' )

#Nearly isotropic tensors are taken as isotropic at low vdoslux, unless 100
#is added to it (here an estimated change of 0.046, below the threshold of
#vdoslux 1 but not of vdoslux 2):
info_a = NC.createInfo( 'ani_vdosdebye.ncmat' )
info_i = NC.createInfo( 'iso_vdosdebye.ncmat' )
for lux, same in ( ( 1, True ), ( 101, False ), ( 2, False ) ):
    ka, ki = ( i.dyninfos[0].extract_custom_knl( vdoslux = lux )
               for i in ( info_a, info_i ) )
    assert same == all( np.array_equal( a, b ) for a, b in
                        zip( kernel_arrays( ka ), kernel_arrays( ki ) ) )
    #The effective temperature (used with the kernel) follows the kernel:
    assert same == ( ka['teff'] == ki['teff'] )
    print( f'vdosdebye vdoslux={lux}: kernel is',
           'isotropic' if same else 'anisotropic',
           f'(Teff {ka["teff"]:.6g}K, isotropic {ki["teff"]:.6g}K)' )
for k in ( 'iso', 'ani' ):
    #(for VDOS entries the spectrum, and therefore Teff, does not depend on the
    #displacements)
    info = NC.createInfo( f'{k}_vdos.ncmat' )
    teffs = { info.dyninfos[0].extract_custom_knl( vdoslux = lux )['teff']
              for lux in ( 1, 3, 103 ) }
    assert len( teffs ) == 1

#The free-standing extractKnl with a Debye temperature gives the kernels of
#VDOSDebye entries, with and without displacement tensors:
for k in ( 'iso', 'ani' ):
    info = NC.createInfo( f'{k}_vdosdebye.ncmat' )
    di = info.dyninfos[0]
    sites = info.atominfos[0].sites
    shapes = ( [ ( s['multiplicity'], s['uij_eigenvalues'] ) for s in sites ]
               if k == 'ani' else None )
    for lux in ( 1, 3, 103 ):
        k1 = di.extract_custom_knl( vdoslux = lux )
        k2 = NC.vdos.extractKnl( None, di.atomData.averageMassAMU(),
                                 di.temperature, vdoslux = lux,
                                 scatxs = di.atomData.scatteringXS(),
                                 debye_temperature = di.debyeTemperature(),
                                 displacement_shapes = shapes )
        assert all( np.array_equal( a, b ) for a, b in
                    zip( kernel_arrays( k1 ), kernel_arrays( k2 ) ) )
        assert k1['teff'] == k2['teff']
print( 'extractKnl with debye_temperature OK' )

#Malformed input to the kernel queries and to extractKnl gives BadInput:
info = NC.createInfo( 'ani_vdos.ncmat' )
bad = { 'kernel query, nan Emax': lambda : info._query( 'kernel', '0', '3',
                                                         'nan', '' ),
        'kernel query, negative Emax': lambda : info._query( 'kernel', '0',
                                                             '3', '-1', '' ),
        'kernel query, missing argument': lambda : info._query( 'kernel', '0',
                                                                '3', '0' ),
        'vdos kernel query, nan Emax':
        lambda : NC.misc.evaluate_query( [ 'vdos', 'kernel',
                                           np.asarray( [ 0.01, 0.05 ] ),
                                           np.asarray( [ 1.0, 2.0, 1.0 ] ),
                                           '1', '24', '293', '3', 'nan', '',
                                           '' ] ),
        'debyekernel query, mass 0':
        lambda : NC.misc.evaluate_query( [ 'vdos', 'debyekernel', '300', '1', '0',
                                   '293', '3', '0', '', '' ] ),
        'debyekernel query, nan Emax':
        lambda : NC.misc.evaluate_query( [ 'vdos', 'debyekernel', '300', '1', '24',
                                   '293', '3', 'nan', '', '' ] ),
        'extractKnl without vdos and debye_temperature':
        lambda : NC.vdos.extractKnl( None, 24.0, 293.0 ),
        'extractKnl with both vdos and debye_temperature':
        lambda : NC.vdos.extractKnl( info.dyninfos[0], 24.0, 293.0,
                                     debye_temperature = 300.0 ) }
for descr, fct in bad.items():
    try:
        fct()
    except NC.NCBadInput:
        print( f'{descr}: BadInput' )
    else:
        raise SystemExit( f'{descr}: no error' )

#VDOSDebye element with two different site shapes: grouped treatment and
#per-entry kernels (which approximate the axis spectra in this case):
NC.registerInMemoryFileData( 'two_vdosdebye.ncmat', """NCMAT v8
@CELL
  lengths 4 4 4
  angles 90 90 90
@SPACEGROUP
  1
@ATOMSITES
  Mg 0 0 0 uij 0.0075 0.0075 0.015 0 0 0
  Mg 0.5 0.5 0.5 uij 0.005 0.005 0.02 0 0 0
@DYNINFO
  element Mg
  fraction 1
  type vdosdebye
  debye_temp 300
""" )
sc3, sc103 = ( NC.createScatter( f'two_vdosdebye.ncmat;comp=inelas;vdoslux={lux}' )
               for lux in ( 3, 103 ) )
x3, x103 = ( sc.crossSectionIsotropic( energies ) for sc in ( sc3, sc103 ) )
assert np.max( np.abs( x3 / x103 - 1 ) ) < 5e-3
print( 'vdosdebye with two site shapes: grouped and separate cross sections'
       ' agree within 0.5%' )
#Sampling of the grouped treatment (by parts, see VDOSDebyeGroupData) against
#the kernels of the entries: mean energy transfer and scattering angle cosine:
for E in ( 1e-3, 0.025, 0.1 ):
    (e3, mu3), (e103, mu103) = ( sc.sampleScatterIsotropic( E, repeat = 400000 )
                                 for sc in ( sc3, sc103 ) )
    assert abs( np.mean( E - e3 ) / np.mean( E - e103 ) - 1 ) < 0.02
    assert abs( np.mean( mu3 ) - np.mean( mu103 ) ) < 0.01
print( 'vdosdebye with two site shapes: grouped and separate sampling agree'
       ' (mean energy transfer within 2%, mean mu within 0.01)' )

#Kernels from Python use the vdoslux of the cfgData of the Info object unless
#a vdoslux is given:
for dname in dyns:
    info3 = NC.createInfo( f'ani_{dname}.ncmat' )
    info1 = NC.createInfo( f'ani_{dname}.ncmat;vdoslux=1' )
    assert dict( info3.cfgData ) == {} and dict( info1.cfgData ) == { 'vdoslux': 1 }
    di3, di1 = info3.dyninfos[0], info1.dyninfos[0]
    def same( k1, k2 ):
        return all( np.array_equal( a, b ) for a, b in
                    zip( kernel_arrays( k1 ), kernel_arrays( k2 ) ) )
    assert same( di1.loadKernel(), di1.loadKernel( vdoslux = 1 ) )
    assert same( di3.loadKernel(), di1.loadKernel( vdoslux = 3 ) )
    assert not same( di1.loadKernel(), di3.loadKernel() )
    assert same( di1.extract_custom_knl(), di3.extract_custom_knl( vdoslux = 1 ) )
    assert di1.extract_custom_knl()['teff'] == di3.extract_custom_knl( vdoslux = 1 )['teff']
    #(the energy grid of the entry, empty unless specified in the data)
    assert di1.loadKernel()['egrid'].size == 0
print( 'loadKernel and extract_custom_knl use the vdoslux of the Info by default' )
