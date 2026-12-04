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

# Tests of CIFLoader and NCMATComposer used in with-blocks, after which any
# use raises NCLogicError.

import NCTestUtils.enable_fpe # noqa F401
import gc
import inspect
import NCrystalDev as NC
from NCrystalDev.cifutils import CIFLoader
from NCrystalDev.ncmat import NCMATComposer
from NCrystalDev.misc import evaluate_query as q
from NCTestUtils.dirs import test_data_dir

cif = str( test_data_dir / 'dummy_D.cif' )
n0 = q( [ 'handle', 'count' ] )

def ncount():
    return q( [ 'handle', 'count' ] ) - n0

def show( title, fct, *args, **kwargs ):
    try:
        res = fct( *args, **kwargs )
    except ( NC.NCException, TypeError, ValueError ) as e:
        res = f'{e.__class__.__name__}: {e}'
    print( f'{title}: {res}' )

def dummy_call( obj, name ):
    #Accesses obj.name, and calls it (with None for all required parameters)
    #if it is a method:
    a = inspect.getattr_static( obj, name )
    if isinstance( a, ( staticmethod, classmethod ) ):
        return 'static method, so not affected'
    v = getattr( obj, name )
    if not callable( v ):
        return 'no error'
    args, kwargs = [], {}
    for p in inspect.signature( v ).parameters.values():
        if p.default is not p.empty:
            continue
        if p.kind == p.KEYWORD_ONLY:
            kwargs[p.name] = None
        elif p.kind in ( p.POSITIONAL_ONLY, p.POSITIONAL_OR_KEYWORD ):
            args.append( None )
    v( *args, **kwargs )
    return 'no error'

def check_all_unusable( obj, extra_names = () ):
    #Uses all public attributes (and extra_names) of obj, which must all raise
    #the same NCLogicError:
    names = sorted( n for n in dir( obj ) if not n.startswith('_') )
    names += list( extra_names )
    msgs = {}
    for n in names:
        try:
            res = dummy_call( obj, n )
        except NC.NCLogicError as e:
            res = f'NCLogicError: {e}'
        except ( NC.NCException, TypeError, ValueError ) as e:
            res = f'{e.__class__.__name__}: {e}'
        msgs.setdefault( res, [] ).append( n )
    for res, lst in msgs.items():
        print( f'  {res}' )
        print( f'    ({len(lst)} attributes: {", ".join(lst)})' )

def new_loader():
    return CIFLoader( cif, quiet = True, refiner = 'none' )

print( '==> CIFLoader with-block' )
with new_loader() as lc:
    print( 'live handles in block:', ncount() )
    cellsg = lc.cellsg
    print( 'cellsg in block:', cellsg['spacegroup'] )
    text = lc.create_ncmat()
    composer = lc.create_ncmat_composer()
print( 'live handles after block:', ncount() )
print( 'use after block:' )
check_all_unusable( lc, [ '_crystal' ] )
show( 'with-block again', lambda : lc.__enter__() )
show( '__exit__ again', lambda : lc.__exit__( None, None, None ) )
show( 'composer created in block still works',
      lambda : composer.create_ncmat() == text )

print( '==> CIFLoader with-block exited by an exception' )
try:
    with new_loader() as lc2:
        print( 'live handles in block:', ncount() )
        raise ValueError( 'from block' )
except ValueError as e:
    print( 'caught:', repr( e ) )
print( 'live handles after block:', ncount() )
show( 'use after block', lambda : lc2.sites )

print( '==> CIFLoader without with-block' )
lc3 = new_loader()
print( 'live handles:', ncount() )
print( 'same NCMAT data:', lc3.create_ncmat() == text )
del lc3
gc.collect()
print( 'live handles after del:', ncount() )

print( '==> NCMATComposer with-block' )
with NCMATComposer.from_cif( cif, quiet = True, refiner = 'none' ) as c:
    show( 'same NCMAT data', lambda : c.create_ncmat() == text )
    clone = c.clone()
print( 'use after block:' )
check_all_unusable( c, [ '__call__' ] )
show( 'with-block again', lambda : c.__enter__() )
show( '__exit__ again', lambda : c.__exit__( None, None, None ) )
show( 'NCMATComposer(c)', lambda : NCMATComposer( c ) )
show( 'clone created in block still works',
      lambda : clone.create_ncmat() == text )

print( '==> NCMATComposer with-block exited by an exception' )
try:
    with NCMATComposer( text ) as c:
        raise ValueError( 'from block' )
except ValueError as e:
    print( 'caught:', repr( e ) )
show( 'use after block', lambda : c.create_ncmat() )
print( 'live handles at end:', ncount() )
