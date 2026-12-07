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

# NEEDS: numpy spglib subprocess

# The NCMAT text of CIF data from the C++ writer, from the NCMATComposer of
# the same CIFLoader and from the CIF factory must be identical (cf.
# NCTestUtils/cifncmat.py), for the CIF files in tests/data and a selection of
# the synthetic ones (long_cifsynth_*.py compare the first two for all of
# them). Also checks that the "spglib" structure refiner is available for
# cfg-strings in NCRYSTAL_SLIMPYINIT mode.

import NCTestUtils.cifncmat as cn
import NCTestUtils.cifsynth as cs


def test_slimpyinit():
    #Fresh process, since NCRYSTAL_SLIMPYINIT is read when importing:
    import subprocess
    import sys

    from NCTestUtils.env import ncsetenv
    f, = [ f for f in cn.data_files()
           if f.name == 'Wyckoff1963_Sulphor_0011255.cif' ]
    code = ( 'import NCrystalDev.core as c\n'
             f'i = c.createInfo({str(f)+";cif.refiner=spglib"!r})\n'
             'print(len(i.atominfos), "atoms")\n' )
    ncsetenv( 'SLIMPYINIT', '1' )
    try:
        rv = subprocess.run( [ sys.executable, '-c', code ],
                             capture_output = True, text = True,
                             check = False )
    finally:
        ncsetenv( 'SLIMPYINIT', None )
    if rv.returncode != 0:
        raise SystemExit( f'Subprocess failed:\n{rv.stdout}\n{rv.stderr}' )
    print( f'{f.name} with cif.refiner=spglib in NCRYSTAL_SLIMPYINIT mode:',
           rv.stdout.strip().splitlines()[-1] )

if __name__ == '__main__':
    cn.run( cn.data_files() + [ f for f in cs.all_files()
                                if f.name in cs.short_test_files ] )
    test_slimpyinit()
