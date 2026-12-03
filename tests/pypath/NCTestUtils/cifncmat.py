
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
# CIF::writeNCMAT, via the ["cif","ncmat",...] query) and from the Python
# route (CIFLoader and NCMATComposer), which must be identical, with various
# options.

import difflib
import pathlib

import NCrystalDev as NC
from NCrystalDev.cifutils import CIFLoader
from NCrystalDev.misc import evaluate_query
from NCrystalDev.msg import MsgCtrl

from .dirs import test_data_dir

#Options (applied to both routes):
variants = ( ( 'default', {} ),
             ( 'no refinement', { 'refine': False } ),
             ( 'fallback Debye temperature', { 'fbdt': 123.0 } ),
             ( 'uiso temperature', { 'uisotemp': 77.0 } ),
             ( 'remapping', { 'remap': ( 'O', '0.5 O16 0.5 O18' ) } ),
             ( 'atom data',
               { 'atomdata': ( 'Si', '28.09u 4.1491fm 0.004b 0.171b' ) } ) )

def _texts( f, permissive, *, refine = True, remap = None, atomdata = None,
            fbdt = None, uisotemp = None ):
    #NCMAT texts (python, cpp) of the CIF file f:
    with MsgCtrl( block = [ 'info', 'warning' ] ):
        lc = CIFLoader( f, quiet = True, permissive = permissive,
                        refine_with_spglib = refine,
                        uiso_temperature = uisotemp )
        kw = { 'remap': [ remap ] } if remap else {}
        if fbdt:
            kw['fallback_debye_temp'] = fbdt
        c = lc.create_ncmat_composer( quiet = True, **kw )
        if atomdata:
            c.update_atomdb( *atomdata )
        py = c.create_ncmat()
        opts = list( lc._composer_query_options )
        if remap:
            opts.append( f'remap={remap[0]} is {remap[1]}' )
        if atomdata:
            opts.append( f'atomdata={atomdata[0]} {atomdata[1]}' )
        if fbdt:
            opts.append( f'fallback_debye_temp={fbdt!r}' )
        q = [ 'cif', 'ncmat', '1', 'permissive' if permissive else 'strict' ]
        for o in opts:
            q += [ 'RAWDATA', o ]
        q += [ 'RAWDATA', lc.cifsrc.name or '', 'RAWDATA', lc._cifdata ]
        cpp = evaluate_query( q )
    return py, cpp

def compare( f, **kw ):
    #Compares the texts of f (strict mode, or permissive if strict fails).
    #Returns False if it can not be loaded either way:
    for permissive in ( False, True ):
        try:
            py, cpp = _texts( f, permissive, **kw )
        except NC.NCBadInput:
            continue
        if py != cpp:
            print( ''.join( difflib.unified_diff( py.splitlines( True ),
                                                  cpp.splitlines( True ),
                                                  'python', 'c++' ) ) )
            raise SystemExit( f'Different NCMAT texts for {f.name} ({kw})' )
        return True
    return False

def run( files ):
    """Compare the texts of the files with all variants of the options."""
    for f in files:
        res = [ descr for descr, kw in variants if compare( f, **kw ) ]
        print( f'{f.name}: '
               + ( f'identical texts ({", ".join( res )})' if res
                   else 'not loadable' ) )

def data_files():
    return sorted( pathlib.Path( test_data_dir ).glob( '*.cif' ) )
