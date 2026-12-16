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

#Inelastic cross sections and sampling (next-gen kernels) at extreme energies:
#direct kernels without a suggested Emax, sampling far above Emax and at very
#low energies.

import NCTestUtils.enable_fpe # noqa F401
import NCTestUtils.enable_testdatapath # noqa F401
import NCrystalDev.core as nccore
from NCTestUtils.sab import extract_scathelper_uids

def xs_and_sampling( cfgstr, ekins ):
    sc = nccore.createScatter( cfgstr + ';comp=inelas' )
    assert len( extract_scathelper_uids( sc ) ) > 0
    print(f'{cfgstr}:')
    for e in ekins:
        xs = sc.crossSectionIsotropic( e )
        ef, mu = sc.sampleScatterIsotropic( e, repeat = 1000 )
        assert xs > 0.0
        assert ( ef > 0.0 ).all() and ( abs( mu ) <= 1.0 ).all()
        print(f'   E={e:g}eV: xs={xs:.3g}b, 1000 scatterings sampled')

def main():
    #Direct kernel without suggested Emax, and sampling far above Emax and at
    #very low energies:
    xs_and_sampling( 'benzene_solid_100K_sabsmall.ncmat',
                     [ 1e-7, 0.025, 2.0, 50.0 ] )
    #At E/kT~1e-10 the kinematic range near beta=0 is below the first alpha
    #point:
    xs_and_sampling( 'stdlib::LiquidWaterH2O_T293.6K.ncmat', [ 2.5e-12 ] )
    #VDOS-based kernel:
    xs_and_sampling( 'stdlib::Al_sg225.ncmat', [ 2.5e-12, 1e-7, 0.025, 20.0 ] )

if __name__ == '__main__':
    main()
