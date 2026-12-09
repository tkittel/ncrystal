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

# Test that NCMATComposer can write more than 100 generic labels (X1, X2, ...,
# beyond X99 only in NCMAT v8), and that the resulting data loads.

import NCTestUtils.enable_fpe # noqa F401
import NCrystalDev as NC

def test( nlabels ):
    c = NC.NCMATComposer()
    c.set_cellsg( a = 50.0, b = 51.0, c = 52.0, alpha = 90, beta = 90,
                  gamma = 90, spacegroup = 1 )
    pos = []
    for i in range( nlabels ):
        lbl = f'mix{i}'
        f = ( i + 1 ) / ( nlabels + 1 )
        c.set_composition( lbl, f'{f!r} Al {1.0-f!r} Cu' )
        c.set_dyninfo_debyetemp( lbl, 300.0 )
        pos.append( ( lbl, ( i % 10 ) / 10, ( ( i // 10 ) % 10 ) / 10,
                      ( i // 100 ) / 10 ) )
    c.set_atompos( pos )
    #(the grid of positions has a higher symmetry, which is not the point here):
    data = c.create_ncmat( verify_crystal_structure = False )
    lbls = sorted( { ll.split()[0] for ll in data.splitlines()
                     if ll.strip().startswith( 'X' ) and ' is ' in ll },
                   key = lambda x : int( x[1:] or 0 ) )
    print( f'{nlabels} labels: {len(lbls)} generic labels, e.g.'
           f' {lbls[:2]} ... {lbls[-2:]}' )
    info = NC.directLoad( data, cfg_params = 'dcutoff=5', doScatter = False,
                          doAbsorption = False ).info
    print( f'  loaded: {info.stateOfMatter()} with'
           f' {len(info.atominfos)} atom roles' )

test( 99 )
test( 150 )
