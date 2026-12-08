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
# ["cif","load",...] and ["cif","ncmatfile",ID] queries), without refinement:
# natural order of the labels, formulas, source descriptions, Uij, fallbacks,
# options and errors.

import NCrystalDev as NC
from NCrystalDev._cifloadimpl import load_crystal_raw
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

def query( data, *, name = 'test.cif', dbid = '', **opts ):
    #The NCMAT text with option values opts (keys as the cif.<name>
    #variables):
    h, _ = load_crystal_raw( name, dbid, data, options = opts, quiet = False )
    with h:
        return evaluate_query( [ 'cif', 'ncmatfile', h.hid() ] )['text']

def show( descr, data, **kw ):
    print( f'==> {descr}' )
    for line in query( data, **kw ).splitlines():
        print( f'   {line}'.rstrip() )

def bad( descr, data, **kw ):
    try:
        query( data, **kw )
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
    show( 'NaCl, unnamed, with options', nacl, uisotemp = '77',
          remap = 'Na is 0.5 Na 0.5 K',
          atomdata = 'Cl 35.45u 9.577fm 5.3b 33.5b', name = '' )
    show( 'NaCl, temperature with unit, several remappings and atom data'
          ' lines, refiner 0 (none), Hall symbol',
          nacl, uisotemp = '50C', refiner = '0',
          remap = 'Na is 0.5 Na 0.5 K@Cl is 0.9 Cl 0.1 Br',
          atomdata = 'K 39.1u 3.67fm 0.27b 2.1b@Br 79.9u 6.79fm 0.1b 6.9b',
          spacegroup = '-F 4 2 3' )
    #Equivalent sites (not related by symmetry) merged or not:
    def p1( uiso ):
        return cifdata( 'P 1', ( 3.1, 4.3, 5.7 ),
                        [ ( 'Al1', 'Al', 0, 0, 0, 1, uiso ),
                          ( 'Al2', 'Al', 0.31, 0.12, 0.23, 1, uiso ),
                          ( 'Al3', 'Al', 0.62, 0.47, 0.71, 1, uiso ) ] )
    for o, uiso in ( ( { 'nomerge': False }, 0.01 ),
                     ( { 'nomerge': True }, 0.01 ),
                     ( { 'fallbackdt': '0C' }, None ) ):
        print( f'==> P1 with three equivalent Al sites, {o}'
               f'{"" if uiso else ", no Uiso"}:' )
        for line in query( p1( uiso ), **o ).splitlines():
            if not line.startswith( '#' ):
                print( f'   {line}' )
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
          fallbackdt = '250' )
    show( 'Uij', cifdata( 'P 1', ( 3.0, 4.0, 5.0 ),
                          [ ( 'Al1', 'Al', 0, 0, 0, 1, 0.01 ),
                            ( 'O1', 'O', 0.5, 0.5, 0.5, 1, 0.02 ) ],
                          uij = [ ( 'Al1', 0.01, 0.012, 0.014, 0, 0, 0 ) ] ) )
    show( 'no Uiso, default fallback Debye temperature', cifdata( 'P 1', ( 3, 3, 3 ),
                                                [ ( 'Al1', 'Al', 0, 0, 0, 1,
                                                    None ) ] ) )
    for o in ( { 'fallbackdt': '-1' }, { 'fallbackdt': 'x' },
               { 'uisotemp': '0' }, { 'atomdata': ' ' },
               { 'atomdata': 'Cl 35.45u 9.577fm 5.3b 33.5b@' },
               { 'remap': 'bla' }, { 'remap': 'Na is K@bla' },
               { 'refiner': 'a:b' }, { 'tol_uij': '0' },
               { 'tol_symprec': '1Aa' }, { 'spacegroup': 'F m -3 m @' },
               { 'spacegroup': 'P 62 2 (0 0 4)' },
               #(empty values are values, not the defaults):
               { 'refiner': '' }, { 'spacegroup': '' }, { 'remap': '' },
               { 'atomdata': '' }, { 'uisotemp': '' }, { 'block': '' },
               { 'block': 'a b' }, { 'block': 'nosuchblock' } ):
        bad( f'bad option {o!r}', nacl, **o )
    #Malformed queries (argument counts, PERMISSIVE or NOMERGE not "0" or
    #"1", option values without "_", bad or released handles, unknown key
    #"ncmat"):
    ok = [ '0', '0', 'RAWMODE', *( [ '' ] * 10 ), 'x', 'y' ]
    h, _ = load_crystal_raw( 'x.cif', '', nacl, options = {}, quiet = True )
    released = h.hid()
    h.release()
    for q in ( [ 'cif', 'load', '0', '', 'x.cif' ],
               [ 'cif', 'load', '0', '', *ok[:-1] ],
               [ 'cif', 'load', '0', '', *ok, 'z' ],
               [ 'cif', 'load', '2', '', *ok ],
               [ 'cif', 'load', '0', '', *ok[:2], 'RAWDATA', *ok[3:] ],
               [ 'cif', 'load', '0', '', '', *ok[1:] ],
               [ 'cif', 'load', '0', '', 'true', *ok[1:] ],
               [ 'cif', 'load', '0', '', ok[0], '2', *ok[2:] ],
               [ 'cif', 'load', '0', '', *ok[:3], 'spglib', *ok[4:] ],
               [ 'cif', 'load', '0', '', *ok[:4], 'P 1', *ok[5:] ],
               [ 'cif', 'crystal' ], [ 'cif', 'composerstate', 'x', 'y' ],
               [ 'cif', 'ncmatfile', 'x' ], [ 'cif', 'ncmatfile', released ],
               [ 'cif', 'ncmat', '0', '', *ok ] ):
        try:
            evaluate_query( q )
        except NC.NCBadInput as e:
            print( f'==> {q}: NCBadInput({str(e)!r})' )
        else:
            raise SystemExit( f'Did not fail: {q}' )

if __name__ == '__main__':
    main()
