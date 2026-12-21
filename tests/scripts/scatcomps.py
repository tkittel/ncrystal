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

# Tests of the ["util","scatcomps",...] query, detecting the scattering
# components of a material and checking that they add up to the total.

import NCTestUtils.enable_fpe # noqa F401
import NCrystalDev as NC
from NCrystalDev.misc import evaluate_query as q
from NCrystalDev.exceptions import NCBadInput
from NCTestUtils.common import ensure_error

def show_check( res ):
    print( '    comps:', res['comps'], ' ok:', res['ok'] )
    for e, t, s in zip( res['ekin'], res['total'], res['sum'] ):
        print( f'    E={e:g}eV total={t:.6g}b sum={s:.6g}b' )

def main():
    al = NC.createTextData('stdlib::Al_sg225.ncmat').rawData
    #At 5000K the cheaper inelas probe (vdoslux<=2) fails, so the retry with
    #the material's own vdoslux is also tested:
    for cfg in [ 'Al_sg225.ncmat;lux=2',
                 'Al_sg225.ncmat;comp=inelas,coh_elas;lux=2',
                 'CaO2H2_sg164_CalciumHydroxide.ncmat;temp=5000K',
                 'phases<0.5*Al_sg225.ncmat;vdoslux=1&0.5*Cu_sg225.ncmat>;lux=2',
                 'gasmix::He',
                 'void.ncmat' ]:
        print(cfg)
        print( '  detect:', q( ['util','scatcomps','detect',cfg] ) )
        if 'temp=5000K' not in cfg:
            print( '  check:' )
            show_check( q( ['util','scatcomps','check',cfg] ) )
    for dtype in ( 'ncmat', '' ):
        print(f'Raw data (DATATYPE="{dtype}"):')
        print( '  detect:',
               q( ['util','scatcomps','detect','temp=200K;lux=2',al,dtype] ) )
        print( '  check:' )
        show_check( q( ['util','scatcomps','check','temp=200K;lux=2',al,dtype] ) )

    usage = ( 'Invalid scatcomps query (usage: ["util","scatcomps",MODE,CFGSTR]'
              ' or ["util","scatcomps",MODE,CFGSTR,TEXTDATA,DATATYPE] with'
              ' MODE "detect" or "check")' )
    for bad in ( ['util','scatcomps'],
                 ['util','scatcomps','detect'],
                 ['util','scatcomps','bla','Al_sg225.ncmat'],
                 ['util','scatcomps','check','Al_sg225.ncmat',al] ):
        with ensure_error(NCBadInput,usage):
            q(bad)
    with ensure_error(NCBadInput,'The scatcomps query with MODE "check" does'
                      ' not support oriented materials'):
        q( ['util','scatcomps','check',
            ( 'Al_sg225.ncmat;lux=2;mos=1deg;dir1=@crys_hkl:0,0,1@lab:0,0,1'
              ';dir2=@crys_hkl:1,0,0@lab:1,0,0' )] )

if __name__ == '__main__':
    main()
