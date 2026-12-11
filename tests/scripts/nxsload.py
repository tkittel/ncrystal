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

# Tests of the stdnxs factory, which loads .nxs files by translating them into
# NCMAT data: info dumps of the files in tests/data/nxs, the nxs.ignore_atomdata
# variable, and errors for invalid input.

import NCTestUtils.enable_fpe # noqa F401
from NCTestUtils.dirs import get_named_test_data_dir
import NCrystalDev as NC
from NCrystalDev.datasrc import addCustomSearchDirectory

_nxsdir = get_named_test_data_dir( 'nxs' )
addCustomSearchDirectory( _nxsdir )

def files():
    return sorted( f.name for f in _nxsdir.glob( '*.nxs' ) )

def dump( cfgstr ):
    print( f'==> Info dump of "{cfgstr}":', flush = True )
    info = NC.createInfo( cfgstr )
    info.dump()
    print( flush = True )
    return info

def test_files():
    for fn in files():
        dump( f'{fn};dcutoff=0.9' )

def test_ignore_atomdata():
    #Made-up atom data, which differs clearly from NCrystal's own values:
    data = """space_group = 225
lattice_a = 4.05
add_atom = Al 1.5 0.5 0.25 30.0 0 0 0
"""
    NC.registerInMemoryFileData( 'odd_atomdata.nxs', data )
    for v in ( 0, 1 ):
        info = NC.createInfo( f'odd_atomdata.nxs;nxs.ignore_atomdata={v}' )
        print( f'With nxs.ignore_atomdata={v}:' )
        for ai in info.atominfos:
            print( '  ', ai.atomData.description( True ) )

_valid = """space_group = 225
lattice_a = 4.05
add_atom = Al 3.449 0.0082 0.231 26.98 0 0 0
"""

def test_errors():
    cases = [
        ( 'no space group', _valid.replace( 'space_group = 225\n', '' ) ),
        ( 'no atoms', _valid.split( 'add_atom' )[0] ),
        ( 'no lattice_a', _valid.replace( 'lattice_a = 4.05\n', '' ) ),
        ( 'bad number', _valid.replace( '225', '231' ) ),
        ( 'bad setting', _valid.replace( '225', '227:3' ) ),
        ( 'bad Hall symbol', _valid.replace( '225', 'Q 9 9' ) ),
        ( 'cell incompatible with number', _valid.replace( '225', '141' ) ),
        ( 'cell incompatible with setting', _valid.replace( '225', '166:r' ) ),
        ( '7 fields', _valid.replace( ' 0 0 0', ' 0 0' ) ),
        ( 'bad label', _valid.replace( 'Al ', 'Al1 ' ) ),
        ( 'bad value', _valid.replace( '3.449', '3.4x' ) ),
        ( 'zero mass', _valid.replace( '26.98', '0' ) ),
        ( 'repeated key', _valid + 'lattice_a = 4.05\n' ),
        ( 'inconsistent sites', _valid + 'add_atom = Al 3.5 0.0082 0.231 26.98 0.5 0.5 0.5\n' ),
        ( 'same site twice', _valid + 'add_atom = Al 3.449 0.0082 0.231 26.98 0.5 0.5 0\n' ),
    ]
    for i, ( descr, data ) in enumerate( cases ):
        fn = f'nxserr{i}.nxs'
        NC.registerInMemoryFileData( fn, data )
        try:
            NC.createInfo( fn )
            print( f'{descr}: no error' )
        except NC.NCBadInput as e:
            print( f'{descr}: NCBadInput: {e}' )

test_files()
test_ignore_atomdata()
test_errors()
