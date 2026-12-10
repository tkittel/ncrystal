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

# Tests of ["createhandle",TYPE,...], which creates query handles.

import NCTestUtils.enable_fpe # noqa F401
import gc
import NCrystalDev as NC
from NCrystalDev.misc import evaluate_query as q
from NCrystalDev._queryhandle import QueryHandle

def count():
    return q( [ 'handle', 'count' ] )

n0 = count()
def ncount():
    return count() - n0

def show( title, fct, *args ):
    try:
        res = fct( *args )
    except NC.NCException as e:
        res = f'{e.__class__.__name__}: {e}'
    print( f'{title}: {res}' )

#MatCfg handles from cfg-strings and from text data:
hm = QueryHandle( q( [ 'createhandle', 'matcfg', 'RAWDATA',
                       'Al_sg225.ncmat;temp=200K' ] ) )
print( 'after matcfg from cfg-string:', ncount() )
data = NC.createTextData( 'Al_sg225.ncmat' ).rawData
for dt in ( '', 'ncmat' ):
    hd = QueryHandle( q( [ 'createhandle', 'matcfg', 'RAWDATA', 'temp=200K',
                           'RAWDATA', data, dt ] ) )
    print( f'after matcfg from text data (datatype "{dt}"):', ncount() )
    hd.release()
show( 'matcfg used as other handle type', q,
      [ 'infohandle', hm.hid(), 'basic' ] )
hm.release()

show( 'matcfg without RAWDATA', q,
      [ 'createhandle', 'matcfg', 'Al_sg225.ncmat' ] )
show( 'matcfg bad cfg', q,
      [ 'createhandle', 'matcfg', 'RAWDATA', 'nonexisting.ncmat' ] )
show( 'matcfg bad cfg parameter', q,
      [ 'createhandle', 'matcfg', 'RAWDATA', 'Al_sg225.ncmat;foo=1' ] )
show( 'matcfg text data bad usage', q,
      [ 'createhandle', 'matcfg', 'RAWDATA', '', 'RAWDATA', data ] )
#Info handles from MatCfg handles:
hm = QueryHandle( q( [ 'createhandle', 'matcfg', 'RAWDATA',
                       'Al_sg225.ncmat;temp=200K' ] ) )
hi = QueryHandle( q( [ 'createhandle', 'info', hm.hid() ] ) )
hm_id = hm.hid()
hm.release()
print( 'info handle usable after releasing matcfg handle:',
       q( [ 'infohandle', hi.hid(), 'structure' ] )['spacegroup'] )
show( 'info from info handle', q, [ 'createhandle', 'info', hi.hid() ] )
hi.release()
show( 'info from released handle', q, [ 'createhandle', 'info', hm_id ] )
show( 'info without id', q, [ 'createhandle', 'info' ] )

#All three from one MatCfg handle:
hm = QueryHandle( q( [ 'createhandle', 'matcfg', 'RAWDATA',
                       'Al_sg225.ncmat;temp=200K' ] ) )
before = ncount()
r = q( [ 'createhandle', 'multi', hm.hid() ] )
print( 'multi keys:', list( r.keys() ), 'new handles:', ncount() - before )
print( 'multi info:', q( [ 'infohandle', r['info'], 'structure' ] )['a'],
       'scatter:', q( [ 'processhandle', r['scatter'], 'describe' ] )['type'],
       'absorption:',
       q( [ 'processhandle', r['absorption'], 'describe' ] )['type'] )
for k in ( 'info', 'scatter', 'absorption' ):
    q( [ 'handle', 'release', r[k] ] )
show( 'multi without id', q, [ 'createhandle', 'multi' ] )
hm.release()

show( 'unknown type', q, [ 'createhandle', 'foo' ] )
show( 'no type', q, [ 'createhandle' ] )

gc.collect()
print( 'at end:', ncount() )
