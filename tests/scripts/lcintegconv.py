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

# The integration of layered crystal cross sections over crystallite rotations
# converges slowly for some inputs at the smallest mosprec. These must give a
# result close to that at a larger mosprec, not an exception.

import NCTestUtils.enable_fpe # noqa F401
import NCrystalDev.core as nccore
from NCrystalDev.constants import wl2ekin

cases = [
    ( 'Al_sg225.ncmat;mos=0.1deg', 2.8634854789522435,
      (-0.9489868699186994, 0.3152835339392214, -0.004495992516171658) ),
    ( 'Al_sg225.ncmat;mos=20deg', 0.8889983037363494,
      (0.5437702421936452, -0.7759921521150269, -0.31960929830114976) ),
    ( 'Mg_sg194.ncmat;mos=0.001deg', 1.5416834404490312,
      (0.1338918428622711, 0.9909959507560789, 5.243255331612725e-10) ),
]
orient = ';dir1=@crys_hkl:0,0,1@lab:0,0,1;dir2=@crys_hkl:1,0,0@lab:1,0,0'
orient += ';lcaxis=@crys_hkl:0,0,1;lcmode=0'

for cfg, wl, d in cases:
    xs = {}
    for p in ('1e-5','1e-7'):
        sc = nccore.createScatter( f'{cfg}{orient};mosprec={p}' )
        xs[p] = sc.crossSection( wl2ekin(wl), d )
    rd = abs( xs['1e-7'] - xs['1e-5'] ) / xs['1e-5']
    assert rd < 1e-4, rd
    print(f'{cfg} wl={wl:.6f}: xs={xs["1e-7"]:.6g} barn, agrees with mosprec=1e-5')
