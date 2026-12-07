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

# NEEDS: numpy spglib

# CIFLoader with symmetry equivalent sites given separately (P1, also in a
# primitive cell): symmetry detection with site data, .sites with anisotropic
# displacements, the warning and dropping of tensors which are not symmetry
# images of each other, and the tolerances. Results are compared (via Bragg
# reflections, which depend on the tensors) with the same structures given in
# their space group.

import NCTestUtils.enable_fpe # noqa F401
import numpy as np
import NCrystalDev as NC
import NCrystalDev._sgsymimpl as sgs
from NCrystalDev.cifutils import CIFLoader
from NCrystalDev.misc import evaluate_query

keys = ( 'u11', 'u22', 'u33', 'u12', 'u13', 'u23' )

def cif_text( cell, hm, sites, ops = None, mults = None, header = '' ):
    #sites: (label, element, pos, occu, uiso, aniso dict or None)
    ll = ( [ header ] if header else [] ) + [ 'data_test' ]
    ll += [ f'_cell_length_{k} {cell[k]!r}' for k in 'abc' ]
    ll += [ f'_cell_angle_{k} {cell[k]!r}' for k in ('alpha','beta','gamma') ]
    ll += [ f"_symmetry_space_group_name_H-M '{hm}'" ]
    if ops:
        ll += [ 'loop_', '_symmetry_equiv_pos_as_xyz' ]
        ll += [ f"'{o}'" for o in ops ]
    ll += [ 'loop_', '_atom_site_label', '_atom_site_type_symbol',
            '_atom_site_fract_x', '_atom_site_fract_y', '_atom_site_fract_z',
            '_atom_site_occupancy', '_atom_site_U_iso_or_equiv' ]
    ll += [ '_atom_site_symmetry_multiplicity' ] if mults else []
    for i, ( lbl, el, p, occ, uiso, _ ) in enumerate( sites ):
        ll.append( f'{lbl} {el} {p[0]!r} {p[1]!r} {p[2]!r} {occ!r} {uiso!r}'
                   + ( f' {mults[i]}' if mults else '' ) )
    if any( s[5] for s in sites ):
        ll += [ 'loop_', '_atom_site_aniso_label' ]
        ll += [ f'_atom_site_aniso_U_{k[1:]}' for k in keys ]
        for lbl, _, _, _, _, u in sites:
            if u:
                ll.append( lbl + ' ' + ' '.join( repr( u[k] ) for k in keys ) )
    return '\n'.join( ll ) + '\n'

def expand( setting, cell, asym ):
    #All positions of the asymmetric unit, with rotated tensors:
    ops = evaluate_query( [ 'sgsym', 'info', 'strict', setting ] )['ops']
    res = []
    for lbl, el, p, occ, uiso, u in asym:
        e = sgs._expand_sites( ops, cell, [ sgs.SymSite( key = lbl, pos = p,
                                                         ustd = u ) ] )
        for i, x in enumerate( e ):
            res.append( ( f'{lbl}_{i}', el, x.pos, occ, uiso, x.ustd ) )
    return res

def load( txt, **kw ):
    return CIFLoader( txt, quiet = True, uisotemp = 300, **kw )

def expect_error( descr, txt, **kw ):
    try:
        load( txt, **kw )
    except NC.NCBadInput as e:
        print( f'   {descr}: rejected: {e}' )
    else:
        raise SystemExit( f'{descr}: not rejected' )

def bragg( lc ):
    info = lc.create_ncmat_composer().load( 'dcutoff=0.5' ).info
    return sorted( ( round( h.d, 9 ), round( h.f2 * h.mult, 6 ) )
                   for h in info.hklObjects() )

def same_bragg( b1, b2 ):
    return len( b1 ) == len( b2 ) and all(
        abs( x[0] - y[0] ) < 1e-6
        and abs( x[1] - y[1] ) < 1e-5 * max( 1.0, x[1] )
        for x, y in zip( b1, b2 ) )

def show( name, lc ):
    print( f'== {name}: sg={lc.cellsg["spacegroup"]["number"]}'
           f' nsites={len(lc.sites)}' )
    for s in lc.sites:
        u = s['aniso']
        us = ( ' aniso=' + ' '.join( f'{u[k]:.6g}' for k in keys )
               if u else '' )
        print( f'   {",".join(s["cif_labels"]):24} mult={s["multiplicity"]}'
               f' occu={s["occupancy"]:g} uiso={s["uiso"]:.6g}{us}' )
    for s in lc.sites:
        assert set( s.keys() ) == { 'cif_labels', 'composition', 'occupancy',
                                    'position', 'multiplicity', 'uiso',
                                    'aniso' }

rutile = { 'a': 4.594, 'b': 4.594, 'c': 2.959,
           'alpha': 90.0, 'beta': 90.0, 'gamma': 90.0 }
u_ti = { 'u11': 0.006, 'u22': 0.006, 'u33': 0.004,
         'u12': 0.0005, 'u13': 0.0, 'u23': 0.0 }
u_o = { 'u11': 0.009, 'u22': 0.009, 'u33': 0.006,
        'u12': -0.003, 'u13': 0.0, 'u23': 0.0 }
asym_rutile = [ ( 'Ti1', 'Ti', ( 0.0, 0.0, 0.0 ), 1.0,
                  sgs._ueq_from_ustd( u_ti, rutile ), u_ti ),
                ( 'O1', 'O', ( 0.305, 0.305, 0.0 ), 1.0,
                  sgs._ueq_from_ustd( u_o, rutile ), u_o ) ]

def test_rutile():
    ref = load( cif_text( rutile, 'P 42/m n m', asym_rutile ) )
    show( 'rutile, P42/mnm', ref )
    bref = bragg( ref )
    p1 = expand( '136', rutile, asym_rutile )
    lc = load( cif_text( rutile, 'P 1', p1 ) )
    show( 'rutile, P1', lc )
    assert lc.cellsg['spacegroup']['number'] == 136
    assert all( s['aniso'] for s in lc.sites )
    assert same_bragg( bref, bragg( lc ) )
    print( '   Bragg reflections identical to P42/mnm' )
    #Unrotated copies (as in some exported files):
    p1b = [ ( lbl, el, p, occ, uiso, ( u_ti if el == 'Ti' else u_o ) )
            for lbl, el, p, occ, uiso, _ in p1 ]
    txt = cif_text( rutile, 'P 1', p1b )
    expect_error( 'rutile, P1, unrotated tensor copies', txt )
    lc = load( txt, permissive = True )
    show( 'rutile, P1, unrotated tensor copies, permissive', lc )
    for w, _ in lc.warnings:
        print( '   warning:', w )
    assert not any( s['aniso'] for s in lc.sites )
    #Occupancies of the two Ti positions differ, which lowers the symmetry:
    p1c = [ ( lbl, el, p, ( 0.46 if lbl == 'Ti1_0' else
                            0.54 if lbl == 'Ti1_1' else occ ), uiso, u )
            for lbl, el, p, occ, uiso, u in p1 ]
    lc = load( cif_text( rutile, 'P 1', p1c ) )
    show( 'rutile, P1, Ti occupancies 0.46/0.54', lc )
    assert lc.cellsg['spacegroup']['number'] != 136
    #Tiny differences are within the tolerances, larger ones not:
    p1d = [ ( lbl, el, p, ( 0.9997 if lbl == 'Ti1_1' else occ ), uiso, u )
            for lbl, el, p, occ, uiso, u in p1 ]
    for tol in ( None, 1e-4 ):
        lc = load( cif_text( rutile, 'P 1', p1d ), tol_occu = tol )
        show( f'rutile, P1, Ti occupancies 1/0.9997, tol_occu={tol}', lc )

def test_symmetry_information():
    #Listed operations and multiplicities, consistent or not:
    ops = evaluate_query( [ 'sgsym', 'info', 'strict', '136' ] )['ops']
    good = cif_text( rutile, 'P 42/m n m', asym_rutile, ops = ops,
                     mults = [ 2, 4 ] )
    lc = load( good )
    show( 'rutile, with listed operations and multiplicities', lc )
    #(site multiplicities in the CIF data are not used):
    show( 'rutile, wrong multiplicities (ignored)',
          load( cif_text( rutile, 'P 42/m n m', asym_rutile, ops = ops,
                          mults = [ 2, 2 ] ) ) )
    #An unparsable operation: rejected, but in permissive mode the symbol is
    #used:
    bad = good.replace( f"'{ops[1]}'", "'x+500/999,y,z'" )
    expect_error( 'unparsable operation', bad )
    lc = load( bad, permissive = True )
    show( 'rutile, unparsable operation, permissive', lc )
    for w, _ in lc.warnings:
        print( '   warning:', w )
    #Cell slightly inconsistent with the space group (accepted since spglib
    #finds the same space group), or more than that (rejected):
    #(Uiso values are the Ueq of the tensors in the given cell; tested with
    #and without tensors):
    for gamma, with_uij in ( ( 90.002, True ), ( 90.5, True ),
                             ( 90.5, False ) ):
        c = dict( rutile, gamma = gamma )
        asym = [ ( lbl, el, pos, occ, sgs._ueq_from_ustd( u, c ),
                   u if with_uij else None )
                 for lbl, el, pos, occ, _, u in asym_rutile ]
        txt = cif_text( c, 'P 42/m n m', asym )
        descr = f'rutile, gamma={gamma}' + ( '' if with_uij else ', no uij' )
        if gamma < 90.1:
            lc = load( txt )
            show( descr, lc )
            for w, _ in lc.warnings:
                print( '   warning:', w )
            assert lc.cellsg['spacegroup']['number'] == 136
        else:
            expect_error( descr, txt )

def test_primitive():
    #C2/c with tensors on both sites, given in P1 in a primitive cell:
    conv = { 'a': 9.7, 'b': 8.9, 'c': 5.3, 'alpha': 90.0, 'beta': 105.6,
             'gamma': 90.0 }
    u_si = { 'u11': 0.012, 'u22': 0.016, 'u33': 0.010, 'u12': 0.002,
             'u13': 0.003, 'u23': -0.0015 }
    u_o = { 'u11': 0.020, 'u22': 0.014, 'u33': 0.017, 'u12': 0.0,
            'u13': 0.004, 'u23': 0.0 }
    asym = [ ( 'Si1', 'Si', ( 0.11, 0.23, 0.37 ), 1.0,
               sgs._ueq_from_ustd( u_si, conv ), u_si ),
             ( 'O1', 'O', ( 0.0, 0.41, 0.25 ), 1.0,
               sgs._ueq_from_ustd( u_o, conv ), u_o ) ]
    ref = load( cif_text( conv, 'C 1 2/c 1', asym ) )
    show( 'C2/c', ref )
    allc = expand( '15:b1', conv, asym )
    L = np.array( sgs._cellparams_to_spglib_lattice( conv ) ).T
    M = np.array( [ [ 0.5, 0.5, 0 ], [ -0.5, 0.5, 0 ], [ 0, 0, 1 ] ] )
    Lp = L @ M
    v = [ Lp[:,i] for i in range(3) ]
    n = [ float( np.linalg.norm( e ) ) for e in v ]
    def ang( i, j ):
        return float( np.degrees( np.arccos( np.dot( v[i], v[j] )
                                             / ( n[i] * n[j] ) ) ) )
    prim = { 'a': n[0], 'b': n[1], 'c': n[2], 'alpha': ang(1,2),
             'beta': ang(0,2), 'gamma': ang(0,1) }
    Minv = np.linalg.inv( M )
    sites, seen = [], []
    for lbl, el, p, occ, uiso, u in allc:
        x = tuple( float( q ) % 1.0 for q in Minv @ np.array( p ) )
        if any( np.max( np.abs( ( np.array( x ) - y + 0.5 ) % 1.0 - 0.5 ) )
                < 1e-9 for y in seen ):
            continue
        seen.append( np.array( x ) )
        uf = Minv @ sgs._ustd_to_ustar( u, conv ) @ Minv.T
        sites.append( ( lbl, el, x, occ, uiso, sgs._ustar_to_ustd( uf, prim ) ) )
    lc = load( cif_text( prim, 'P 1', sites ) )
    show( 'C2/c given in P1 in a primitive cell', lc )
    assert lc.cellsg['spacegroup']['number'] == 15
    assert all( s['aniso'] for s in lc.sites )
    bref = bragg( ref )
    assert same_bragg( bref, bragg( lc ) )
    print( '   Bragg reflections identical to C2/c' )

    #As written by pymatgen for primitive cells: the asymmetric unit with
    #symmetry operations in the primitive basis, but the standard symbol:
    from fractions import Fraction
    def fmtop( R, t ):
        comps = []
        for i in range(3):
            c = ''
            for j, v in enumerate( 'xyz' ):
                k = round( R[i][j] )
                if k:
                    c += ( '+' if k > 0 and c else '' ) + ( '-' if k < 0 else '' )
                    c += ( f'{abs(k)}*' if abs(k) != 1 else '' ) + v
            f = Fraction( float( t[i] ) % 1.0 ).limit_denominator( 12 )
            c += f'+{f}' if f else ''
            comps.append( c )
        return ','.join( comps )
    ops = []
    for o in evaluate_query( [ 'sgsym', 'info', 'strict', '15:b1' ] )['ops']:
        R, t = sgs._parse_xyz_op( o )
        Rp, tp = Minv @ R @ M, ( Minv @ t ) % 1.0
        s = fmtop( Rp, tp )
        if s not in ops:
            ops.append( s )
    asym_p = []
    for lbl, el, p, occ, uiso, u in asym:
        x = tuple( float( q ) % 1.0 for q in Minv @ np.array( p ) )
        uf = Minv @ sgs._ustd_to_ustar( u, conv ) @ Minv.T
        asym_p.append( ( lbl, el, x, occ, uiso, sgs._ustar_to_ustd( uf, prim ) ) )
    txt = cif_text( prim, 'C 1 2/c 1', asym_p, ops = ops, mults = [ 4, 2 ],
                    header = '# generated using pymatgen' )
    #(listed operations forming a group which is not that of a tabulated
    #setting are rejected, but in permissive mode the sites are expanded with
    #them into P1, giving the C2/c structure. Other unusable operations are
    #rejected also in permissive mode, as the cell does not fit the space
    #group of the symbol):
    expect_error( 'primitive cell with listed operations', txt )
    lc = load( txt, permissive = True )
    show( 'primitive cell with listed operations, permissive', lc )
    assert lc.cellsg['spacegroup']['number'] == 15
    assert same_bragg( bref, bragg( lc ) )
    print( '   Bragg reflections identical to C2/c' )
    for bad, descr in ( ( txt.replace( f"'{ops[1]}'\n", '' ),
                          'missing operation' ),
                        ( txt.replace( f"'{ops[1]}'\n",
                                       "'x+500/999,y,z'\n" ),
                          'unparsable operation' ) ):
        for permissive in ( False, True ):
            expect_error( f'{descr}, permissive={permissive}', bad,
                          permissive = permissive )
    #Operations of a tabulated group (P -1) disagreeing with the symbol:
    expect_error( 'operations of a tabulated smaller group',
                  txt.replace( f"'{ops[2]}'\n", '' ).replace(
                      f"'{ops[3]}'\n", '' ) )

def test_centred_triclinic():
    #Operations of C -1 (not a tabulated setting) are used in permissive mode
    #to expand the sites into P1. The cell is then twice the standard (P -1)
    #cell of spglib, which must follow the change of basis to keep the
    #tensors:
    cell = { 'a': 7.1, 'b': 9.3, 'c': 6.2,
             'alpha': 86.0, 'beta': 101.0, 'gamma': 94.0 }
    u1 = { 'u11': 0.011, 'u22': 0.008, 'u33': 0.013,
           'u12': 0.002, 'u13': -0.001, 'u23': 0.003 }
    u2 = { 'u11': 0.007, 'u22': 0.009, 'u33': 0.006,
           'u12': -0.001, 'u13': 0.002, 'u23': 0.0 }
    sites = [ ( 'Si1', 'Si', ( 0.11, 0.23, 0.37 ), 1.0,
                round( sgs._ueq_from_ustd( u1, cell ), 6 ), u1 ),
              ( 'O1', 'O', ( 0.32, 0.08, 0.71 ), 1.0,
                round( sgs._ueq_from_ustd( u2, cell ), 6 ), u2 ) ]
    txt = cif_text( cell, 'C -1', sites,
                    ops = [ 'x,y,z', '-x,-y,-z', 'x+1/2,y+1/2,z',
                            '-x+1/2,-y+1/2,-z' ] )
    expect_error( 'C -1', txt )
    #(the cells differ, so the Bragg cross sections per atom are compared,
    #which depend on the tensors at the 0.5% level here):
    wl = np.linspace( 0.5, 8.0, 300 )
    xs = {}
    for refiner in ( 'none', 'spglib' ):
        lc = load( txt, permissive = True, refiner = refiner )
        show( f'C -1, permissive, refiner={refiner}', lc )
        assert all( s['aniso'] for s in lc.sites )
        xs[refiner] = NC.directMultiCreate(
            lc.create_ncmat(), 'temp=300K;comp=coh_elas;dcutoff=0.5'
        ).scatter.xsect( wl = wl )
    diff = np.max( np.abs( xs['none'] - xs['spglib'] ) )
    assert diff < 1e-6 * np.max( xs['none'] )
    print( '   Bragg cross sections identical with and without refinement' )

def test_p1():
    #A structure without symmetry beyond P1 (warned about), refined or not:
    cell = { 'a': 5.1, 'b': 5.6, 'c': 6.3,
             'alpha': 81.0, 'beta': 97.0, 'gamma': 104.0 }
    sites = [ ( 'Si1', 'Si', ( 0.11, 0.23, 0.37 ), 1.0, 0.01, None ),
              ( 'O1', 'O', ( 0.52, 0.71, 0.86 ), 1.0, 0.015, None ) ]
    for refine in ( True, False ):
        lc = load( cif_text( cell, 'P 1', sites ),
                   refiner = 'spglib' if refine else 'none' )
        show( f'triclinic, P1, refine={refine}', lc )
        for w, _ in lc.warnings:
            print( '   warning:', w )
        assert lc.cellsg['spacegroup']['number'] == 1

test_rutile()
test_symmetry_information()
test_primitive()
test_centred_triclinic()
test_p1()
