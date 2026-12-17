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

# NCMATComposer.from_info round trips: loading the NCMAT data it writes gives
# back the same material, or with make_dynamics_isotropic() the same material
# without uij.

import NCTestUtils.enable_fpe # noqa F401
import NCrystalDev as NC
from NCTestUtils.dirs import test_data_dir

def nacl( extra_cl = '' ):
    return f"""NCMAT v8
@CELL
  cubic 5.64
@SPACEGROUP
  225
@ATOMSITES
  Na 0 0 0
  Cl 1/2 1/2 1/2{extra_cl}
@ATOMOCCUPANCIES
  Na 0.9
@DYNINFO
  element Na
  fraction 9/19
  type vdosdebye
  debye_temp 300
@DYNINFO
  element Cl
  fraction 10/19
  type vdosdebye
  debye_temp 300
"""

def summary( info, without_uij = False ):
    #Nested lists of the properties to compare, with numbers as floats:
    r = [ str( info.stateOfMatter() ), info.density, info.getTemperature(),
          sorted( ( a.displayLabel(), f ) for f, a in info.composition ) ]
    if info.isCrystalline():
        si = info.structure_info
        r.append( [ si[k] for k in ( 'spacegroup', 'a', 'b', 'c', 'alpha',
                                     'beta', 'gamma', 'n_positions' ) ] )
    for ai in ( info.atominfos if info.hasAtomInfo() else [] ):
        sites = sorted( ( s['multiplicity'],
                          None if without_uij else s['uij_eigenvalues'] )
                        for s in ( ai.sites or [] ) )
        r.append( [ ai.atomData.displayLabel(), ai.occupancy, ai.msd,
                    sorted( ai.positions ), sites ] )
    return r

def same( a, b ):
    if isinstance( a, ( list, tuple ) ):
        return ( isinstance( b, ( list, tuple ) ) and len( a ) == len( b )
                 and all( same( x, y ) for x, y in zip( a, b ) ) )
    if isinstance( a, float ) or isinstance( b, float ):
        return abs( a - b ) <= 1e-9 * max( 1.0, abs( a ) )
    return a == b

def check( descr, info, isotropic = False ):
    c = NC.NCMATComposer.from_info( info )
    if isotropic:
        c.make_dynamics_isotropic()
    info2 = c.loadInfo()
    s1, s2 = summary( info, without_uij = isotropic ), summary( info2 )
    if not same( s1, s2 ):
        raise SystemExit(f'{descr} changed in round trip:\n  {s1}\n  {s2}')

def load_text( data ):
    return NC.directLoad( data, doScatter = False, doAbsorption = False ).info

def main():
    fns = [ f.fullKey for f in NC.browseFiles( factory = 'stdlib' ) ]
    for fn in fns:
        check( fn, NC.createInfo( fn ) )
    print('All stdlib files round trip')
    check( 'NaCl with occupancy', load_text( nacl() ) )
    print('NaCl with occupancy round trips')
    check( 'NaCl with occupancy and uij',
           load_text( nacl( ' uij 0.012 0.012 0.012 0 0 0' ) ) )
    print('NaCl with occupancy and uij round trips')
    #Sites set after from_info, in a space group with several settings:
    c = NC.NCMATComposer.from_info( NC.createInfo( 'stdlib::Sn_sg141.ncmat' ) )
    c.set_atomsites( [ ( 'Sn', 0, 0, 0, [ 0.01, 0.01, 0.008, 0, 0, 0 ] ) ] )
    info = c.loadInfo()
    assert info.structure_info['spacegroup_setting'] == '141:1'
    assert all( s['uij'] for ai in info.atominfos for s in ai.sites )
    print('Sn_sg141.ncmat takes sites with uij after from_info')
    for fn in ( 'uij_YAG.ncmat', 'uij_CalciumHydroxide.ncmat',
                'uij_AlphaQuartz.ncmat' ):
        info = load_text( ( test_data_dir / fn ).read_text() )
        check( fn, info )
        print(f'{fn} round trips')
        check( fn, info, isotropic = True )
        print(f'{fn} round trips with make_dynamics_isotropic()')

if __name__ == '__main__':
    main()
