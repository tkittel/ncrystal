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

# Tests of query handles: objects kept in the C++ layer between queries
# (QueryImpl::addHandle), owned by QueryHandle objects in Python.

import NCTestUtils.enable_fpe # noqa F401
import ctypes
import gc
import NCrystalDev as NC
from NCrystalDev.misc import evaluate_query as q
from NCrystalDev._chooks import _get_raw_cfcts
from NCrystalDev._queryhandle import QueryHandle
from NCrystalDev._locatelib import get_libpath_and_namespace

def count():
    return q( [ 'handle', 'count' ] )

def store( *args ):
    return QueryHandle( q( [ 'test', 'handlestore', *args ] )['handle'] )

def get( hid ):
    return q( [ 'test', 'handleget', hid ] )

def show( title, fct, *args ):
    try:
        res = fct( *args )
    except NC.NCException as e:
        res = f'{e.__class__.__name__}: {e}'
    print( f'{title}: {res}' )

n0 = count()
def ncount():
    return count() - n0

h1 = store( 'A', 'hello' )
h2 = store( 'A', 'world' )
hb = store( 'B' )
print( 'live handles:', ncount() )
show( 'get h1', get, h1.hid() )
show( 'get h2', get, h2.hid() )
show( 'get hb as A', get, hb.hid() )

hid1 = h1.hid()
h1.release()
print( 'after release of h1:', ncount() )
show( 'h1.hid()', h1.hid )
show( 'get released id', get, hid1 )
show( 'release released id', q, [ 'handle', 'release', hid1 ] )
h1.release()
print( 'after second release of h1:', ncount() )

for bad in ( '0', '999999999', 'abc', '-1', '' ):
    show( f'get id "{bad}"', get, bad )
    show( f'release id "{bad}"', q, [ 'handle', 'release', bad ] )

show( 'bad handle query', q, [ 'handle', 'count', '1' ] )
show( 'bad handle query', q, [ 'handle', 'foo' ] )

del h2
gc.collect()
print( 'after del h2:', ncount() )

with store( 'A', 'in block' ) as h:
    show( 'get in with-block', get, h.hid() )
    print( 'in with-block:', ncount() )
print( 'after with-block:', ncount() )
show( 'hid() after with-block', h.hid )

try:
    with store( 'A', 'raising' ) as h:
        print( 'in raising with-block:', ncount() )
        raise RuntimeError( 'some error' )
except RuntimeError as e:
    print( 'caught:', e )
print( 'after raising with-block:', ncount() )

#Ids are never reused:
ids = [ int( store( 'B' ).hid() ) for i in range( 3 ) ]
print( 'increasing ids:', ids == sorted( set( ids ) ) )
gc.collect()

#Query handles of Info objects (["infohandle",ID,KEY,...]):
create = _get_raw_cfcts()['create_queryhandle']
info = NC.createInfo( 'Al_sg225.ncmat' )
hi = QueryHandle( create( info._rawobj ) )
print( 'info handle live handles:', ncount() )
for key in ( 'structure', 'atominfos', 'cfgdata' ):
    same = ( q( [ 'infohandle', hi.hid(), key ], readonly = True )
             == info._query( key ) )
    print( f'infohandle {key} as Info._query:', same )
show( 'infohandle list', q, [ 'infohandle', hi.hid(), 'list' ] )
show( 'infohandle bad key', q, [ 'infohandle', hi.hid(), 'foo' ] )
show( 'infohandle without key', q, [ 'infohandle', hi.hid() ] )
show( 'infohandle with other handle type', q,
      [ 'infohandle', hb.hid(), 'structure' ] )
show( 'get info handle as A', get, hi.hid() )
hid_i = hi.hid()
hi.release()
show( 'infohandle released id', q, [ 'infohandle', hid_i, 'structure' ] )
sc = NC.createScatter( 'Al_sg225.ncmat' )
show( 'create handle for Scatter', create, sc._rawobj )
print( 'after info handle tests:', ncount() )
#Info objects keep their own handle (from Info._query) until deleted:
del info
gc.collect()
print( 'after del info:', ncount() )

del hb
gc.collect()

#Releasing a handle (here by the finalizer of a QueryHandle) while a C error
#is pending must leave that error untouched (garbage collection can run the
#finalizer between any C call and its error check):
_libpath, _ns = get_libpath_and_namespace()
_lib = ctypes.CDLL( str( _libpath ) )
def rawfct( name, restype ):
    f = getattr( _lib, f'ncrystal{_ns}_{name}' if _ns else f'ncrystal_{name}' )
    f.restype = restype
    return f
raw_query = rawfct( 'query', ctypes.c_void_p )
raw_error = rawfct( 'error', ctypes.c_int )
raw_lasterror = rawfct( 'lasterror', ctypes.c_char_p )
raw_clearerror = rawfct( 'clearerror', None )
hp = store( 'B' )
nbefore = ncount()
bad = b'nosuchquery'
r = raw_query( ( ctypes.c_char_p * 1 )( bad ),
               ( ctypes.c_size_t * 1 )( len( bad ) ), ctypes.c_size_t( 1 ),
               None, None, ctypes.c_size_t( 0 ), ctypes.c_uint( 0 ) )
assert not r and raw_error()
errmsg = raw_lasterror()
del hp
gc.collect()
print( 'pending error kept by release in finalizer:',
       raw_error() == 1 and raw_lasterror() == errmsg )
raw_clearerror()
print( 'handle released by finalizer:', ncount() == nbefore - 1 )

print( 'at end:', ncount() )
