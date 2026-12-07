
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


# Comparison of the NCMAT text of CIF data from the C++ writer (cf.
# CIF::writeNCMAT, via CIFLoader.create_ncmat), from the NCMATComposer of the
# same CIFLoader (CIFLoader.create_ncmat_composer) and from the CIF factory for
# a cfg-string with the same options (via the ["cif","factoryncmat",..] query),
# which must be identical, with various options. The factory must also be able
# to load the cfg-string.

import difflib
import pathlib

import NCrystalDev as NC
from NCrystalDev.cifutils import CIFLoader
from NCrystalDev.misc import evaluate_query
from NCrystalDev.msg import MsgCtrl

from .dirs import test_data_dir

#Options (of the CIFLoader):
variants = ( ( 'default', {} ),
             ( 'no refinement', { 'refine': False } ),
             ( 'fallback Debye temperature', { 'fbdt': 123.0 } ),
             ( 'uiso temperature', { 'uisotemp': 77.0 } ),
             ( 'remapping', { 'remap': ( 'O', '0.5 O16 0.5 O18' ) } ),
             ( 'atom data',
               { 'atomdata': ( 'Si', '28.09u 4.1491fm 0.004b 0.171b' ) } ) )

def _cfgstr( f, permissive, *, refine = True, remap = None, atomdata = None,
             fbdt = None, uisotemp = None ):
    #Cfg-string of the CIF file f with the options:
    c = [ str( f ), 'cif.refiner=' + ( 'spglib' if refine else 'none' ) ]
    if permissive:
        c.append( 'cif.permissive=1' )
    if uisotemp is not None:
        c.append( f'cif.uisotemp={uisotemp}' )
    if fbdt is not None:
        c.append( f'cif.fallbackdt={fbdt}' )
    if remap:
        c.append( f'cif.remap={remap[0]} is {remap[1]}' )
    if atomdata:
        c.append( 'cif.atomdata=' + ' '.join( atomdata ) )
    return ';'.join( c )

def _texts( f, permissive, *, refine = True, remap = None, atomdata = None,
            fbdt = None, uisotemp = None ):
    #NCMAT texts (python, cpp, factory) of the CIF file f:
    with MsgCtrl( block = [ 'info', 'warning' ] ):
        lc = CIFLoader( f, quiet = True, permissive = permissive,
                        refiner = 'spglib' if refine else 'none',
                        uisotemp = uisotemp, fallbackdt = fbdt,
                        remap = [ remap ] if remap else None,
                        atomdata = ( [ ' '.join( atomdata ) ] if atomdata
                                     else None ) )
        py = lc.create_ncmat_composer().create_ncmat()
        cpp = lc.create_ncmat()
        cfgstr = _cfgstr( f, permissive, refine = refine, remap = remap,
                          atomdata = atomdata, fbdt = fbdt,
                          uisotemp = uisotemp )
        fact = evaluate_query( [ 'cif', 'factoryncmat', cfgstr ] )['text']
    return py, cpp, fact, cfgstr

def _diff( a, b, na, nb ):
    print( ''.join( difflib.unified_diff( a.splitlines( True ),
                                          b.splitlines( True ), na, nb ) ) )

def compare( f, load = False, **kw ):
    #Compares the texts of f (strict mode, or permissive if strict fails),
    #and loads the cfg-string if load is True. Returns False if it can not be
    #loaded either way:
    for permissive in ( False, True ):
        try:
            py, cpp, fact, cfgstr = _texts( f, permissive, **kw )
        except NC.NCBadInput:
            continue
        for t, n in ( ( cpp, 'c++' ), ( fact, 'factory' ) ):
            if py != t:
                _diff( py, t, 'python', n )
                raise SystemExit( f'Different NCMAT texts for {f.name}'
                                  f' ({kw}, {n})' )
        if load:
            with MsgCtrl( block = [ 'info', 'warning' ] ):
                NC.createInfo( cfgstr )
        return True
    return False

def run( files ):
    """Compare the texts of the files with all variants of the options."""
    for f in files:
        res = [ descr for descr, kw in variants
                if compare( f, load = ( descr == 'default' ), **kw ) ]
        print( f'{f.name}: '
               + ( f'identical texts ({", ".join( res )})' if res
                   else 'not loadable' ) )

def data_files():
    #(by name, since Windows paths compare case-insensitively):
    return sorted( pathlib.Path( test_data_dir ).glob( '*.cif' ),
                   key = lambda p : p.name )
