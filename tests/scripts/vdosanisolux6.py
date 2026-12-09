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

#At vdoslux 6, kernels of atoms with a triaxial site use 25 orientation points
#with the expansions and grids of vdoslux 5 (grid 770x1770, while those of
#vdoslux 6 are 2000x4000, cf. app_vdosutils).

import NCTestUtils.enable_fpe # noqa F401
import NCrystalDev as NC
import numpy as np

NC.registerInMemoryFileData( 'tri.ncmat', """NCMAT v8
@CELL
  lengths 4 4 4
  angles 90 90 90
@SPACEGROUP
  1
@ATOMSITES
  Pb 0 0 0 uij 0.006 0.01 0.014 0 0 0
@DYNINFO
  element Pb
  fraction 1
  type vdosdebye
  debye_temp 100
""" )
tri = 'tri.ncmat'
def kernel( nm, lux ):
    info = NC.createInfo( f'{nm};temp=20K;vdoslux={lux}' )
    return info.dyninfos[0].loadKernel()
k_tri6, k_tri5 = kernel( tri, 6 ), kernel( tri, 5 )
for descr, k in ( ( 'triaxial, vdoslux 6', k_tri6 ),
                  ( 'triaxial, vdoslux 5', k_tri5 ) ):
    print( f'{descr}: grid {k["alpha"].size}x{k["beta"].size}' )
#Same grid sizes for the triaxial site at vdoslux 5 and 6, but different
#kernels (25 versus 6 orientation points), close to each other (105: the
#kernel of vdoslux 5, without the grouped treatment of Debye entries):
assert k_tri6['alpha'].size == k_tri5['alpha'].size
assert k_tri6['beta'].size == k_tri5['beta'].size
assert not np.array_equal( k_tri6['sab'], k_tri5['sab'] )
energies = np.geomspace( 1e-5, 1.0, 30 )
x6, x5 = ( NC.createScatter( f'{tri};temp=20K;comp=inelas;vdoslux={lux}' )
           .crossSectionIsotropic( energies ) for lux in ( 6, 105 ) )
print( 'largest relative difference of the cross sections at vdoslux 6 and 105'
       f'\n  below 1e-3: {bool( np.max( np.abs( x6 / x5 - 1 ) ) < 1e-3 )}' )
