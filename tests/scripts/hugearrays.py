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

# Tests that queries give the same values with and without the huge-array
# path (where large arrays are transferred separately from the JSON text).

# NEEDS: numpy

import NCTestUtils.enable_fpe # noqa F401
import json
import numpy as np
import NCrystalDev as NC
import NCrystalDev.minimc as ncmmc
from NCrystalDev.hist import Hist1D
from NCrystalDev.misc import evaluate_query as q

def same( a, b ):
    #Compares query results, where arrays from the huge-array path are numpy
    #arrays and others are lists:
    if isinstance( a, dict ):
        return ( isinstance( b, dict ) and a.keys() == b.keys()
                 and all( same( a[k], b[k] ) for k in a ) )
    if isinstance( a, ( list, tuple, np.ndarray ) ):
        return ( isinstance( b, ( list, tuple, np.ndarray ) )
                 and len( a ) == len( b )
                 and all( same( x, y ) for x, y in zip( a, b ) ) )
    return a == b

def check( title, query, query_arrays = None ):
    r0 = q( query, query_arrays, huge_arrays = False )
    r1 = q( query, query_arrays, huge_arrays = True )
    arrays = sorted( k for k, v in r1.items() if isinstance( v, np.ndarray ) )
    print( f'{title}: same values: {same( r0, r1 )}, huge arrays: {arrays}' )

#Kernels:
info = NC.createInfo( 'Al_sg225.ncmat;vdoslux=1' )
check( 'infohandle kernel',
       [ 'infohandle', info._queryhandle_id(), 'kernel', '0', '', '0', '' ] )
check( 'vdos debyekernel',
       [ 'vdos', 'debyekernel', '300', '1', '24', '293', '1', '0', '', '' ] )
di = info.dyninfos[0]
check( 'vdos kernel',
       [ 'vdos', 'kernel', '1.5', '27', '293', '1', '0', '', '' ],
       [ np.asarray( di.vdosOrigEgrid() ), np.asarray( di.vdosOrigDensity() ) ] )

#Standardised VDOS curves:
check( 'vdos standardise',
       [ 'vdos', 'standardise', 'append' ],
       [ np.asarray( di.vdosOrigEgrid() ), np.asarray( di.vdosOrigDensity() ) ] )

#MiniMC histograms, in all unpack modes:
kw = { 'cfgstr': 'Al_sg225.ncmat',
       'scenario': '1.8Aa on 1cm sphere 1e4 times',
       'enginecfg': 'nthreads=1;tally=q;tallybins=q:200:0:10' }
r_dict = ncmmc.run( **kw, unpack = 'dict' )
r_compat = ncmmc.run( **kw, unpack = 'dict_jsoncompat' )
r_json = json.loads( ncmmc.run( **kw, unpack = 'json' ) )
r_obj = ncmmc.run( **kw, unpack = 'object' )
h = r_dict['output']['tally']['q']['total']
hc = r_compat['output']['tally']['q']['total']
hj = r_json['output']['tally']['q']['total']
print( 'mmc dict histogram is Hist1D:', isinstance( h, Hist1D ) )
print( 'mmc contents same in all modes:',
       list( h.contents ) == hc['bindata']['content'] == hj['bindata']['content'] )
print( 'mmc errors same in all modes:',
       list( h.errors ) == list( np.sqrt( hc['bindata']['errorsq'] ) )
       == list( np.sqrt( hj['bindata']['errorsq'] ) ) )
print( 'mmc dict_jsoncompat contents are plain lists:',
       isinstance( hc['bindata']['content'], list ) )
print( 'mmc object type:', type( r_obj ).__name__ )
