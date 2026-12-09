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

# Tests the limit on the warnings listed in the comments of NCMAT data from
# the C++ writer (via the ["cif","ncmat",...] query): many warnings end with a
# note on the hidden ones, and a single huge warning is cut.

from NCrystalDev._cifloadimpl import load_crystal_raw
from NCrystalDev.misc import evaluate_query


def cifdata( authors ):
    lines = [ 'data_test', "_symmetry_space_group_name_H-M 'F m -3 m'",
              '_cell_length_a 5.64', '_cell_length_b 5.64', '_cell_length_c 5.64',
              '_cell_angle_alpha 90', '_cell_angle_beta 90', '_cell_angle_gamma 90',
              'loop_', '_publ_author_name' ]
    lines += [ f"'{a}'" for a in authors ]
    lines += [ 'loop_', '_atom_site_label', '_atom_site_type_symbol',
               '_atom_site_fract_x', '_atom_site_fract_y', '_atom_site_fract_z',
               'Na1 Na 0 0 0', 'Cl1 Cl 0.5 0.5 0.5' ]
    return '\n'.join( lines ) + '\n'

def test( descr, authors ):
    #Each author name with a ';' gives a warning:
    print( f'==> {descr}' )
    h, _ = load_crystal_raw( 'test.cif', '', cifdata( authors ),
                             options = {}, quiet = False )
    with h:
        txt = evaluate_query( [ 'cif', 'ncmatfile', h.hid() ] )['text']
    lines = txt.splitlines()
    i0 = next( i for i, e in enumerate( lines ) if 'WARNINGS were' in e )
    i1 = next( i for i in range( i0 + 2, len( lines ) )
               if lines[i].strip() == '#' )
    wl = lines[i0+2:i1]
    nch = sum( len( e ) - 2 for e in wl )
    print( f'   {len(wl)} lines with {nch} characters of warnings' )
    assert nch <= 5100
    for i, e in enumerate( wl ):
        if i < 4 or i + 4 >= len( wl ):
            print( f'   {e[:70]}{"<...>" if len( e ) > 70 else ""}' )
        elif i == 4:
            print( '   <...>' )

def main():
    test( 'few warnings', [ 'A;1', 'B;2', 'C' ] )
    test( 'many warnings', [ f'Author;{i%150}' for i in range( 200 ) ] )
    test( 'huge first warning', [ ';' + 'x' * 20000, 'A;1' ] )

if __name__ == '__main__':
    main()
