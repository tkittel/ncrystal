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

# Tests of reading CIF data with the C++ CIF parser (the reading stage, before
# grouping and refinement, via NCTestUtils.cifread.read_cif), and of CIFLoader.

import NCTestUtils.enable_fpe # noqa F401
import math
import NCrystalDev as NC
from NCTestUtils.cifread import read_cif
from NCrystalDev._common import warn

def cif( *, hm = 'P 1 21/c 1', itno = '14', ops = None, extra = '',
         sites = None, aniso = None, cell = '5.1 6.3 7.2 90 105 90',
         opstag = '_space_group_symop_operation_xyz' ):
    a, b, c, al, be, ga = cell.split()
    lines = [ 'data_test', f'_cell_length_a {a}', f'_cell_length_b {b}',
              f'_cell_length_c {c}', f'_cell_angle_alpha {al}',
              f'_cell_angle_beta {be}', f'_cell_angle_gamma {ga}' ]
    if hm is not None:
        lines.append( f"_space_group_name_H-M_alt '{hm}'" )
    if itno is not None:
        lines.append( f'_space_group_IT_number {itno}' )
    if ops:
        lines += [ 'loop_', opstag ] + [ f"'{o}'" for o in ops ]
    lines += [ 'loop_', '_atom_site_label', '_atom_site_type_symbol',
               '_atom_site_fract_x', '_atom_site_fract_y',
               '_atom_site_fract_z', '_atom_site_occupancy',
               '_atom_site_U_iso_or_equiv',
               '_atom_site_symmetry_multiplicity' ]
    lines += sites or [ 'O1 O 0.79 0.87 0.63 1 0.0123(4) 4',
                        'Si1 Si 0.11 0.22 0.33 0.5 0.0071 4',
                        'Fe1 Fe 0 0 0 1 ? 2' ]
    if aniso:
        lines += [ 'loop_', '_atom_site_aniso_label' ] + [
            f'_atom_site_aniso_U_{k}' for k in ( '11','22','33','12','13','23' ) ]
        lines += aniso
    return '\n'.join( lines ) + '\n' + extra

def read( txt, permissive = False, spacegroup = None ):
    return read_cif( txt, name = "test.cif", permissive = permissive,
                     warnfct = warn,
                     spacegroup = spacegroup )

def show( descr, c ):
    print( f'{descr}:' )
    print( '   cell:', c.cell )
    for a in c.atoms:
        u = a['aniso']
        print( '   atom:', a['cif_labels'], a['composition'], 'occupancy',
               a['occupancy'], 'multiplicity', len( a['positions'] ),
               'uiso', a['uiso'] and f'{a["uiso"]:.6g}', 'uij',
               u and ' '.join( f'{v:.6g}' for v in u.values() ) )
    print( '   setting:', c.setting )
    print( '   description:', c.description )

def expect_error( descr, txt ):
    try:
        read( txt )
    except NC.NCBadInput as e:
        print( f'{descr}: rejected: {e}' )
    else:
        raise SystemExit( f'{descr}: not rejected' )

def main():
    ops14 = [ 'x, y, z', '-x, y+1/2, -z+1/2', '-x, -y, -z', 'x, -y+1/2, z+1/2' ]
    txt = cif( ops = ops14, extra = "_chemical_formula_sum 'Fe O Si'\n",
               aniso = [ 'O1 0.012(2) 0.009 0.015 0.002 -0.003 0.001',
                         'Si1 0.01 ? 0.01 0 0 0' ] )
    #(tensors with missing values are an error, or ignored if permissive):
    expect_error( 'tensor with missing values', txt )
    c = read( txt, permissive = True )
    show( 'monoclinic, listed operations, tensors', c )
    o1, si1, fe1 = c.atoms
    #(the Ueq of the tensor used, the Si1 tensor ignored, Fe1 without Uiso):
    assert o1['aniso'] and abs( o1['uiso'] - 0.013201 ) < 1e-6
    assert si1['occupancy'] == 0.5
    assert si1['aniso'] is None and fe1['aniso'] is None and fe1['uiso'] is None
    assert c.setting == '14:b1'
    assert c.description['formula'] == 'Fe O Si'
    assert c.cell == { 'a': '5.1', 'b': '6.3', 'c': '7.2', 'alpha': '90',
                          'beta': '105', 'gamma': '90' }
    #Deprecated _symmetry_* tags, no H-M symbol, only the IT number:
    c = read( cif( ops = ops14, hm = None, itno = None,
                   opstag = '_symmetry_equiv_pos_as_xyz',
                   extra = "_symmetry_Int_Tables_number 14\n"
                   "_symmetry_space_group_name_Hall '-P 2ybc'\n" ) )
    show( 'old tags, no H-M symbol', c )
    assert c.setting == '14:b1'
    #Symbols "?" or "." are skipped (the current tag is tried first):
    c = read( cif( hm = None, itno = None,
                   extra = "_space_group_name_H-M_alt ?\n"
                   "_symmetry_space_group_name_H-M 'P 1 21/c 1'\n"
                   "_space_group_IT_number .\n_symmetry_Int_Tables_number 14\n" ) )
    assert c.setting == '14:b1'
    #Explicit override of the setting (with a warning):
    c = read( cif( ops = ops14 ), spacegroup = 'P 1 21/n 1' )
    assert c.setting == '14:b2'
    #Tensors given as B are converted to U (B = 8 pi^2 U):
    warnings = []
    c = read_cif( cif( extra = 'loop_\n_atom_site_aniso_label\n' + ''.join(
        f'_atom_site_aniso_B_{k}\n' for k in ( '11','22','33','12','13','23' ) )
                       + 'O1 1 1 1 0 0 0\n' ), name = 'test.cif',
                  permissive = False, warnfct = warnings.append )
    print( 'tensors as B:', [ a['aniso'] for a in c.atoms ], warnings )
    #Atom counts, a missing type symbol (element from the label and the
    #formula, with a warning), B instead of U:
    txt = cif( extra = "_chemical_formula_sum 'Ca O'\nloop_\n_atom_type_symbol\n"
               '_atom_type_number_in_cell\nO 4\nCa {}\n',
               sites = [ 'O1 O 0.79 0.87 0.63 1 0.0123 4',
                         'CaM1 . 0.11 0.22 0.33 1 0.0071 4' ] ).replace(
                             '_atom_site_U_iso_or_equiv',
                             '_atom_site_B_iso_or_equiv' )
    c = read( txt.format( 4 ) )
    show( 'atom counts, missing type symbol, Biso', c )
    assert c.atoms[1]['composition'] == ( ( 1.0, 'Ca' ), )
    assert abs( c.atoms[0]['uiso'] * 8 * math.pi**2 / 0.0123 - 1 ) < 1e-12
    expect_error( 'wrong atom count', txt.format( 6 ) )
    #Several blocks: the one with sites is used:
    c = read( 'data_first\n_cell_length_a 1\n' + cif() )
    assert len( c.atoms ) == 3
    print( 'block with the sites selected among two' )
    #Missing cell angles are 90 degrees, but missing lengths are an error:
    c = read( '\n'.join( ln for ln in cif().splitlines()
                         if not ln.startswith( '_cell_angle' ) ) )
    assert all( c.cell[k] == '90' for k in ( 'alpha', 'beta', 'gamma' ) )
    print( 'missing cell angles: 90 degrees' )
    expect_error( 'missing cell length',
                  '\n'.join( ln for ln in cif().splitlines()
                             if not ln.startswith( '_cell_length_b' ) ) )
    expect_error( 'two blocks with sites', cif() + cif().replace( 'data_test', 'data_b' ) )
    expect_error( 'syntax error', 'data_x\n_a 1 2\n' )
    expect_error( 'no blocks', '# nothing\n' )
    #Aniso rows go to the sites with their label in order (labels reused):
    c = read( cif( sites = [ 'O1 O 0.1 0.2 0.3 1 ? 4', 'O1 O 0.4 0.2 0.3 1 ? 4',
                             'Si1 Si 0.6 0.2 0.3 1 ? 4' ],
                   aniso = [ 'O1 0.011 0.012 0.013 0 0 0',
                             'Si1 0.021 0.022 0.023 0 0 0',
                             'O1 0.031 0.032 0.033 0 0 0' ] ) )
    u11 = [ a['aniso']['u11'] for a in c.atoms ]
    print( 'reused labels, tensors:', u11 )
    assert u11 == [ 0.011, 0.031, 0.021 ]
    from NCrystalDev.cifutils import CIFLoader
    #All-zero tensors are placeholders for no tensor (the Uiso is used), and
    #errors about tensors name the CIF site:
    for descr, aniso in ( ( 'all-zero tensor', '0 0 0 0 0 0' ),
                          ( 'tensor not positive definite',
                            '0.01 -0.01 0.01 0 0 0' ) ):
        try:
            lc = CIFLoader( cif( sites = [ 'Fe1 Fe 0 0 0 1 0.012 2' ],
                                 aniso = [ f'Fe1 {aniso}' ], ops = ops14 ),
                            quiet = True, refiner = 'none' )
        except NC.NCBadInput as e:
            print( f'{descr}: rejected: {e}' )
        else:
            s, = lc.sites
            print( f'{descr}: uiso {s["uiso"]}, tensor {s["aniso"]}' )
    #Missing coordinates are rejected when loading, also of unoccupied sites:
    from NCrystalDev.cifutils import CIFLoader
    for sites in ( [ 'O1 O ? ? ? 1 ? 4' ],
                   [ 'O1 O 0.1 0.2 0.3 1 ? 4', 'O2 O ? ? ? 0 ? 4' ] ):
        try:
            lc = CIFLoader( cif( sites = sites, ops = ops14 ), quiet = True,
                            refiner = 'none' )
        except NC.NCBadInput as e:
            print( f'sites {sites}: rejected: {e}' )
        else:
            print( f'sites {sites}: loaded {len(lc.sites)} site(s)' )
    #Without spglib, a higher symmetry in the same coordinates is used (here
    #Fm-3m for data in P1), and the NCMAT data passes the verification:
    p1 = ( "data_p1\n_space_group_name_H-M_alt 'P 1'\n_cell_length_a 4.05\n"
           "_cell_length_b 4.05\n_cell_length_c 4.05\nloop_\n"
           "_atom_site_label\n_atom_site_type_symbol\n_atom_site_fract_x\n"
           "_atom_site_fract_y\n_atom_site_fract_z\n"
           "_atom_site_U_iso_or_equiv\nAl1 Al 0 0 0 0.01\n"
           "Al2 Al 0 0.5 0.5 0.01\nAl3 Al 0.5 0 0.5 0.01\n"
           "Al4 Al 0.5 0.5 0 0.01\n" )
    lc = CIFLoader( p1, quiet = True, refiner = 'none',
                    uisotemp = 300 )
    info = NC.directLoad( lc.create_ncmat() ).info
    print( 'P1 data with Fm-3m symmetry, without spglib: space group',
           lc.cellsg['spacegroup']['number'], len( lc.sites ), 'site(s),',
           info.structure_info['spacegroup'] )
    assert lc.cellsg['spacegroup']['number'] == 225
    #The MP id of data from materialsproject.org, from the local data item
    #written when downloading it, or (in older cached files) from a note:
    mpnote = ( '# Note from NCrystal.cifutils: Data from'
               ' materialsproject.org / mp-1234\n' )
    for descr, extra in ( ( 'MP data item',
                            '_[local]_ncrystal_mp_database_code mp-1234\n' ),
                          ( 'MP note', mpnote ) ):
        lc = CIFLoader( cif( ops = ops14, extra = extra ), quiet = True,
                        refiner = 'none' )
        print( f'{descr}: {lc.extracted_description}' )
    #Obsolete parameter names (None meaning not given):
    import warnings
    for kw in ( { 'uiso_temperature': 300, 'refiner': 'none' },
                { 'override_spacegroup': 'P 1', 'refiner': 'none' },
                { 'merge_equiv': True, 'refiner': 'none' },
                { 'refine_with_spglib': False },
                { 'fallback_debye_temp': 300, 'refiner': 'none' },
                { 'refine_with_spglib': None, 'refiner': 'none' },
                { 'mp_apikey': 'abc', 'refiner': 'none' } ):
        with warnings.catch_warnings( record = True ) as wl:
            warnings.simplefilter( 'always' )
            try:
                lc = CIFLoader( cif( ops = ops14 ), quiet = True, **kw )
                res = f'ok, {len(lc.sites)} site(s)'
            except NC.NCBadInput as e:
                res = f'NCBadInput: {e}'
        for w in wl:
            print( f'  warning: {w.message}' )
        print( f'{sorted(kw.items())}: {res}' )
    #Parameters of create_ncmat which moved to CIFLoader:
    lc = CIFLoader( cif( ops = ops14 ), quiet = True, refiner = 'none' )
    for k in ( 'uiso_temperature', 'remap', 'fallback_debye_temp' ):
        try:
            lc.create_ncmat( **{ k : 300 } )
        except NC.NCBadInput as e:
            print( f'create_ncmat({k}=...): NCBadInput: {e}' )
    #Without spglib, the "spglib" refiner gives an ImportError (before any
    #CIF loading or refinement):
    import NCrystalDev._spglibrefine as sr
    def noimport( **kw ):
        raise ImportError('no spglib')
    orig, sr._import_spglib = sr._import_spglib, noimport
    try:
        data = cif( ops = ops14 )
        def refine():
            NC.NCMATComposer.from_cif( data, quiet = True, refiner = 'none',
                                       uisotemp = 300
                                      ).refine_crystal_structure()
        for descr, fct in ( ( 'CIFLoader', lambda : CIFLoader( data ) ),
                            ( 'refine_crystal_structure', refine ) ):
            try:
                fct()
                print( f'{descr} without spglib: no error' )
            except ImportError as e:
                print( f'{descr} without spglib: ImportError: {e}' )
        print( 'CIFLoader without spglib, refiner none:',
               len( CIFLoader( data, quiet = True, refiner = 'none' ).sites ),
               'site(s)' )
    finally:
        sr._import_spglib = orig

if __name__ == '__main__':
    main()
