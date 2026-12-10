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

# Tests of ["textdata",...] (getting text data and registering in-memory
# data).

import NCTestUtils.enable_fpe # noqa F401
import NCrystalDev as NC
from NCrystalDev.misc import evaluate_query as q

def show( title, fct, *args ):
    try:
        res = fct( *args )
    except NC.NCException as e:
        res = f'{e.__class__.__name__}: {e}'
    print( f'{title}: {res}' )

td = q( [ 'textdata', 'RAWDATA', 'Al_sg225.ncmat' ] )
print( 'keys:', list( td.keys() ) )
print( 'same content as createTextData:',
       td['content'] == NC.createTextData( 'Al_sg225.ncmat' ).rawData )
#(path is None for data embedded in the library):
print( 'datatype:', td['datatype'], 'path is str or None:',
       td['path'] is None or isinstance( td['path'], str ) )

data = td['content'] + '# extra line\n'
for d in ( data, data.encode() ):
    name = f'my_{type(d).__name__}_Al.ncmat'
    show( f'register ({type(d).__name__})', q,
          [ 'textdata', 'register', 'RAWDATA', name, 'RAWDATA', d ] )
    print( '   registered content same:',
           NC.createTextData( name ).rawData == data,
           q( [ 'textdata', 'RAWDATA', name ] )['content'] == data )
    print( '   loads:', NC.createInfo( name ).structure_info['spacegroup'] )

show( 'missing', q, [ 'textdata', 'RAWDATA', 'nonexisting.ncmat' ] )
show( 'no RAWDATA', q, [ 'textdata', 'Al_sg225.ncmat' ] )
show( 'register bad usage', q, [ 'textdata', 'register', 'RAWDATA', 'x' ] )
