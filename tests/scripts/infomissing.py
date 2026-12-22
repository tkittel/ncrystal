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


# Tests that Info methods raise clear errors when the requested information is
# missing.

import NCTestUtils.enable_fpe # noqa F401
import NCrystalDev as NC

def test( cfgstr ):
    print(f'Testing "{cfgstr}":')
    info = NC.createInfo( cfgstr )
    for name, fct in [ ( 'getTemperature', info.getTemperature ),
                       ( 'getStructureInfo', info.getStructureInfo ),
                       ( 'structure_info', lambda : info.structure_info ),
                       ( 'dspacingFromHKL',
                         lambda : info.dspacingFromHKL(1,1,1) ),
                       ( 'nHKL', info.nHKL ),
                       ( 'hklList', info.hklList ),
                       ( 'hklObjects', info.hklObjects ),
                       ( 'hklDLower', info.hklDLower ),
                       ( 'hklDUpper', info.hklDUpper ),
                       ( 'hklInfoType', info.hklInfoType ),
                       ( 'hklIsSymEqvGroup', info.hklIsSymEqvGroup ),
                       ( 'getBraggThreshold', info.getBraggThreshold ) ]:
        try:
            fct()
        except NC.NCException as e:
            print(f'  {name}: {e.__class__.__name__}: {e}')
        else:
            print(f'  {name}: OK')

test( 'Al_sg225.ncmat' )
test( 'gasmix::He' )
test( 'LiquidWaterH2O_T293.6K.ncmat' )
test( 'phases<0.5*Al_sg225.ncmat&0.5*gasmix::He>' )
test( 'phases<0.5*Al_sg225.ncmat;temp=100K&0.5*gasmix::He>' )
