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

# NCMAT text of crafted CIF data from the C++ writer (via the
# ["cif","ncmat",...] query), without refinement: natural order of the
# labels, formulas, source descriptions, Uij, fallbacks, options and errors.

import NCrystalDev as NC
from NCrystalDev.misc import evaluate_query


def cifdata( sg, abc, sites, *, fields = None, uij = None ):
    #sites: (label, type symbol, x, y, z, occupancy, uiso or None):
    a, b, c = abc
    lines = [ 'data_test', f"_symmetry_space_group_name_H-M '{sg}'",
              f'_cell_length_a {a}', f'_cell_length_b {b}', f'_cell_length_c {c}',
              '_cell_angle_alpha 90', '_cell_angle_beta 90', '_cell_angle_gamma 90' ]
    lines += [ f'{k} {v}' for k, v in ( fields or {} ).items() ]
    withuiso = any( s[6] is not None for s in sites )
    lines += [ 'loop_', '_atom_site_label', '_atom_site_type_symbol',
               '_atom_site_fract_x', '_atom_site_fract_y', '_atom_site_fract_z',
               '_atom_site_occupancy' ]
    if withuiso:
        lines.append( '_atom_site_U_iso_or_equiv' )
    for s in sites:
        lines.append( ' '.join( str(e) for e in s[:6] )
                      + ( f' {s[6]}' if withuiso else '' ) )
    if uij:
        lines += [ 'loop_', '_atom_site_aniso_label' ]
        lines += [ f'_atom_site_aniso_U_{k}'
                   for k in ( '11', '22', '33', '12', '13', '23' ) ]
        lines += [ ' '.join( str(e) for e in u ) for u in uij ]
    return '\n'.join( lines ) + '\n'

def query( data, *opts, name = 'test.cif', permissive = False ):
    q = [ 'cif', 'ncmat', '0', 'permissive' if permissive else 'strict' ]
    for o in opts:
        q += [ 'RAWDATA', o ]
    return evaluate_query( q + [ 'RAWDATA', name, 'RAWDATA', data ] )

def show( descr, data, *opts, **kw ):
    print( f'==> {descr}' )
    for line in query( data, *opts, **kw ).splitlines():
        print( f'   {line}'.rstrip() )

def bad( descr, data, *opts, **kw ):
    try:
        query( data, *opts, **kw )
    except NC.NCBadInput as e:
        #(without the query and usage in the message):
        print( f'==> {descr}: NCBadInput({str(e).split( ": [" )[0]!r})' )
    else:
        raise SystemExit( f'Did not fail: {descr}' )

def main():
    nacl = cifdata( 'F m -3 m', ( 5.64, 5.64, 5.64 ),
                    [ ( 'Na1', 'Na', 0, 0, 0, 1, 0.0123 ),
                      ( 'Cl1', 'Cl', 0.5, 0.5, 0.5, 1, 0.0105 ) ] )
    show( 'NaCl', nacl )
    show( 'NaCl, unnamed, with options', nacl, 'uiso_temperature=77',
          'remap=Na is 0.5 Na 0.5 K', 'atomdata=Cl 35.45u 9.577fm 5.3b 33.5b',
          name = '' )
    show( 'NaCl, COD id and publication',
          cifdata( 'F m -3 m', ( 5.64, 5.64, 5.64 ),
                   [ ( 'Na1', 'Na', 0, 0, 0, 1, 0.0123 ),
                     ( 'Cl1', 'Cl', 0.5, 0.5, 0.5, 1, 0.0105 ) ],
                   fields = { '_cod_database_code': '1000041',
                              '_publ_section_title': "'A title'",
                              '_journal_name_full': "'A journal'",
                              '_journal_year': '1999' } ) )
    #Twelve mixed sites (labels X1 ... X12 in natural order), with D and
    #fractional counts in the formula:
    sites = []
    for i in range( 12 ):
        x = ( i + 1 ) / 16
        sites += [ ( f'Fe{i}', 'Fe', i / 12, 0, 0, x, None ),
                   ( f'Co{i}', 'Co', i / 12, 0, 0, 1 - x, None ) ]
    sites.append( ( 'D1', 'D', 0, 0.5, 0.5, 0.5, None ) )
    show( 'mixed sites, no Uiso, chosen fallback Debye temperature',
          cifdata( 'P 1', ( 12.0, 3.0, 3.0 ), sites ),
          'fallback_debye_temp=250' )
    show( 'Uij', cifdata( 'P 1', ( 3.0, 4.0, 5.0 ),
                          [ ( 'Al1', 'Al', 0, 0, 0, 1, 0.01 ),
                            ( 'O1', 'O', 0.5, 0.5, 0.5, 1, 0.02 ) ],
                          uij = [ ( 'Al1', 0.01, 0.012, 0.014, 0, 0, 0 ) ] ) )
    show( 'no Uiso, default fallback Debye temperature', cifdata( 'P 1', ( 3, 3, 3 ),
                                                [ ( 'Al1', 'Al', 0, 0, 0, 1,
                                                    None ) ] ) )
    for o in ( 'fallback_debye_temp=-1', 'fallback_debye_temp=x',
               'atomdata=', 'unknown=1', 'remap=bla', 'noequal' ):
        bad( f'bad option {o!r}', nacl, o )

if __name__ == '__main__':
    main()
