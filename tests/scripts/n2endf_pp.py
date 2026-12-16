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

# NEEDS: numpy endf-parserpy

#Conversion of a material with a vdosdebye entry (C), which gets a
#VDOSDebyeGroupScatter process, and a vdos entry (H).

import NCTestUtils.enable_fpe # noqa F401
from NCTestUtils.ncmat2endf_utils import test_cfg
import NCrystalDev as NC
import NCrystalDev._ncmat2endf_impl as ncmat2endf_impl
from NCrystalDev.ncmat2endf import EndfMetaData
ncmat2endf_impl.unit_test_chop_vals[0] = True
ncmat2endf_impl.unit_test_abort_write[0] = 'dump'

cfg = 'Polypropylene_C3H6.ncmat;vdoslux=1'
procs = ncmat2endf_impl._get_scat_proc_names( NC.createScatter( cfg ) )
assert 'VDOSDebyeGroupScatter' in procs, procs

metadata = EndfMetaData()
metadata.set_value( 'MATNUM', {"C":37, "H": 38} )

test_cfg( cfg, material_name='C3H6', check_teff=False,
          endf_metadata=metadata, dump_file=False )
