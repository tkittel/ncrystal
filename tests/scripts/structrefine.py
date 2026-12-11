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

# Tests of the structure refinement infrastructure (cf. NCStructRefiner.hh):
# the spglib refiner via the ["sgsym","refine",...] query, and the passing of
# results, warnings and errors from refiners registered from Python.

import NCTestUtils.enable_fpe # noqa F401
import numpy as np
from NCrystalDev._chooks import _get_raw_cfcts
from NCrystalDev.exceptions import ( NCBadInput, NCCalcError, NCException,
                                     NCLogicError )
from NCrystalDev.misc import evaluate_query

nan = float( 'nan' )

def encode( cell, atoms, positions, setting = 0 ):
    #Flat encoding (cf. encodeRefinableStructure) and labels, with atoms as
    #(label, tag, occupancy, uiso) and positions as (atom_idx, x, y, z, uij):
    v = [ setting ] + list( cell ) + [ len( atoms ) ]
    for _, tag, occu, uiso in atoms:
        v += [ tag, occu, uiso or 0.0 ]
    v.append( len( positions ) )
    for ia, x, y, z, uij in positions:
        v += [ ia, x, y, z ] + ( list( uij ) if uij else [ 0.0 ] * 6 )
    return v, '@'.join( a[0] for a in atoms )

def refine( name, options, cell, atoms, positions, setting = 0 ):
    v, labels = encode( cell, atoms, positions, setting )
    return evaluate_query( [ 'sgsym', 'refine',
                             f'{name}:{options}' if options else name,
                             'RAWDATA', labels ],
                           query_arrays = [ np.asarray( v, dtype=float ) ] )

def show( r ):
    print( f'  setting {r["setting"]}, cell {r["cell"]}' )
    for s in r['sites']:
        print( f'  site {s["position"]} (multiplicity {s["multiplicity"]},'
               f' {"with" if s["uij"] else "no"} uij) from'
               f' {s["source_atoms"]}' )
    for w in r['warnings']:
        print( f'  warning: {w}' )

def expect_error( descr, fct ):
    try:
        fct()
    except NCException as e:
        print( f'{descr} -> {type(e).__name__}: {e}' )
        return
    raise SystemExit( f'{descr}: missing error' )

fcc = [ ( 0, 0, 0 ), ( 0.5, 0.5, 0 ), ( 0.5, 0, 0.5 ), ( 0, 0.5, 0.5 ) ]
cubic = ( 4.05, 4.05, 4.05, 90, 90, 90 )

def refine_one_atom( name, options ):
    return refine( name, options, cubic, [ ( 'A', 0, 1.0, None ) ],
                   [ ( 0, 0, 0, 0, None ) ] )

def test_spglib():
    print( 'Al (fcc in P1):' )
    show( refine( 'spglib', 'quiet=1', cubic, [ ( 'Al', 0, 1.0, None ) ],
                  [ ( 0, ) + p + ( None, ) for p in fcc ] ) )
    print( 'Two labels of the same composition (merged):' )
    show( refine( 'spglib', 'quiet=1', cubic,
                  [ ( 'Al1', 0, 1.0, 0.01 ), ( 'Al2', 0, 1.0, 0.01 ) ],
                  [ ( i // 2, ) + p + ( None, )
                    for i, p in enumerate( fcc ) ] ) )
    print( 'Two labels with different occupancies (not merged):' )
    show( refine( 'spglib', 'quiet=1', cubic,
                  [ ( 'Al1', 0, 1.0, None ), ( 'Al2', 0, 0.5, None ) ],
                  [ ( i // 2, ) + p + ( None, )
                    for i, p in enumerate( fcc ) ] ) )
    print( 'Tensors (isotropic, so symmetry images of each other):' )
    u = ( 0.01, 0.01, 0.01, 0, 0, 0 )
    show( refine( 'spglib', 'quiet=1', cubic, [ ( 'Al', 0, 1.0, None ) ],
                  [ ( 0, ) + p + ( u, ) for p in fcc ] ) )
    #Two positions related by inversion (P-1), with tensors of the same
    #eigenvalues, which must be equal to be each other's images:
    ortho = ( 4.0, 5.0, 6.0, 90, 90, 90 )
    ua, ub = ( 0.01, 0.02, 0.03, 0, 0, 0 ), ( 0.02, 0.01, 0.03, 0, 0, 0 )
    print( 'Tensors of a pair related by inversion:' )
    show( refine( 'spglib', 'quiet=1', ortho, [ ( 'X1', 0, 1.0, None ) ],
                  [ ( 0, 0.1, 0.2, 0.3, ua ), ( 0, 0.9, 0.8, 0.7, ua ) ] ) )
    print( 'Tensors which are not symmetry images of each other:' )
    pos = [ ( 0, 0.1, 0.2, 0.3, ua ), ( 0, 0.9, 0.8, 0.7, ub ) ]
    expect_error( 'strict', lambda : refine( 'spglib', 'quiet=1', ortho,
                                             [ ( 'X1', 0, 1.0, None ) ],
                                             pos ) )
    show( refine( 'spglib', 'quiet=1;permissive=1', ortho,
                  [ ( 'X1', 0, 1.0, None ) ], pos ) )
    #GaI in P1 (from tests/data/cifsynth/cs0521.cif), which is Cm (8) within
    #symprec, but Imm2 (44) once idealised in Cm:
    print( 'Symmetry revealed by idealising the positions:' )
    gai = [ ( 0, 0.0007, 0.3334, 0.3601 ),
            ( 0, 0.667366666667, 0.666733333333, 0.693433333333 ),
            ( 0, 0.334033333333, 0.000066666667, 0.026766666667 ),
            ( 1, 0.3331, 0.0006, 0.7766 ),
            ( 1, 0.999766666667, 0.333933333333, 0.109933333333 ),
            ( 1, 0.666433333333, 0.667266666667, 0.443266666667 ) ]
    show( refine( 'spglib', 'quiet=1',
                  ( 4.4562, 4.4562, 10.9039, 90, 90, 120 ),
                  [ ( 'Ga', 0, 1.0, None ), ( 'I', 1, 1.0, None ) ],
                  [ p + ( None, ) for p in gai ] ) )
    for o in ( 'foo=1', 'quiet=2', 'tol_uij=abc', 'quiet' ):
        expect_error( f'options "{o}"',
                      lambda o = o : refine_one_atom( 'spglib', o ) )

def test_infrastructure():
    register_fct = _get_raw_cfcts()['register_structrefiner']
    seen = []
    def identity( values, options, labels ):
        #Returns each atom as one site (its first position, with the number of
        #positions as multiplicity), in the input setting:
        seen.append( ( options, labels ) )
        natoms = int( values[7] )
        apos = values[ 8 + 3 * natoms + 1 : ]
        res = list( values[:8] )
        for i in range( natoms ):
            ps = [ apos[ 10 * j : 10 * j + 10 ]
                   for j in range( len( apos ) // 10 )
                   if int( apos[ 10 * j ] ) == i ]
            res += list( ps[0][1:4] ) + [ len( ps ) ] + list( ps[0][4:] )
            res += [ 1, i ]
        return res, [ 'first warning', 'second\x07warning' ]
    register_fct( 'test_identity', identity )
    print( 'Identity refiner (input with setting index 517, i.e. 221):' )
    show( refine( 'test_identity', 'some options', cubic,
                  [ ( 'A', 0, 1.0, 0.01 ), ( 'B(2)', 1, 0.5, None ) ],
                  [ ( 0, 0, 0, 0, ( 0.01, 0.02, 0.03, 0.001, 0, 0 ) ),
                    ( 1, 0.5, 0.5, 0.5, None ) ], setting = 517 ) )
    print( f'  refiner saw: {seen}' )
    for name, exc in ( ( 'badinput', NCBadInput( 'bad input' ) ),
                       ( 'calcerror', NCCalcError( 'calc error' ) ),
                       ( 'logicerror', NCLogicError( 'logic error' ) ),
                       ( 'assertion', AssertionError( 'assertion' ) ),
                       ( 'memoryerror', MemoryError() ),
                       ( 'valueerror', ValueError( 'value\x07error' ) ),
                       ( 'keyboardinterrupt', KeyboardInterrupt() ) ):
        def fct( values, options, labels, exc = exc ):
            raise exc
        register_fct( f'test_{name}', fct )
        expect_error( f'refiner raising {type(exc).__name__}',
                      lambda name = name : refine_one_atom( f'test_{name}',
                                                            '' ) )
    #Outputs for the input of refine_one_atom (valid: P1, with one site of
    #multiplicity 1 from atom 0):
    cell = list( cubic )
    def out( setting = 1, cellv = cell, sites = None ):
        if sites is None:
            sites = [ [ 0, 0, 0, 1 ] + [ 0 ] * 6 + [ 1, 0 ] ]
        return ( [ setting ] + cellv + [ len( sites ) ]
                 + [ x for s in sites for x in s ] )
    for descr, o in ( ( 'too short', [ 1, 1, 1 ] ),
                      ( 'too long', out() + [ 0 ] ),
                      ( 'nan cell', out( cellv = [ nan ] + cell[1:] ) ),
                      ( 'invalid cell', out( cellv = cell[:3]
                                             + [ 180, 90, 90 ] ) ),
                      ( 'no setting', out( setting = 0 ) ),
                      ( 'bad setting', out( setting = 531 ) ),
                      ( 'no sites', out( sites = [] ) ),
                      ( 'wrong multiplicity',
                        out( sites = [ [ 0, 0, 0, 2 ] + [ 0 ] * 6
                                       + [ 1, 0 ] ] ) ),
                      ( 'site without source',
                        out( sites = [ [ 0, 0, 0, 1 ] + [ 0 ] * 6
                                       + [ 0 ] ] ) ),
                      ( 'bad source atom',
                        out( sites = [ [ 0, 0, 0, 1 ] + [ 0 ] * 6
                                       + [ 1, 5 ] ] ) ),
                      ( 'huge site count',
                        [ 1 ] + cell + [ 1e6 ] + [ 0 ] * 11 ),
                      ( 'two sites at one position',
                        out( sites = [ [ 0, 0, 0, 1 ] + [ 0 ] * 6
                                       + [ 1, 0 ] ] * 2 ) ),
                      ( 'two sites at one position across the cell edge',
                        out( sites = [ [ 0, 0, 0, 1 ] + [ 0 ] * 6
                                       + [ 1, 0 ],
                                       [ 1 - 1e-12, 1, -1e-12, 1 ]
                                       + [ 0 ] * 6 + [ 1, 0 ] ] ) ) ):
        register_fct( 'test_badoutput',
                      lambda v, opt, lbls, o = o : ( o, [] ) )
        expect_error( f'refiner output {descr}',
                      lambda : refine_one_atom( 'test_badoutput', '' ) )
    register_fct( 'test_badoutput',
                  lambda v, opt, lbls : ( out( sites = [ [ 0, 0, 0, 1 ]
                                                         + [ 0 ] * 6
                                                         + [ 2, 0, 1 ] ] ),
                                          [] ) )
    expect_error( 'refiner output merging atoms of different tags',
                  lambda : refine( 'test_badoutput', '', cubic,
                                   [ ( 'A', 0, 1.0, None ),
                                     ( 'B', 1, 1.0, None ) ],
                                   [ ( 0, 0, 0, 0, None ),
                                     ( 1, 0.5, 0.5, 0.5, None ) ] ) )
    #The "spglib" refiner without spglib:
    import NCrystalDev._spglibrefine as sr
    def noimport( **kw ):
        raise ImportError( 'no spglib' )
    orig, sr._import_spglib = sr._import_spglib, noimport
    try:
        expect_error( 'spglib refiner without spglib',
                      lambda : refine_one_atom( 'spglib', '' ) )
    finally:
        sr._import_spglib = orig
    expect_error( 'unknown refiner',
                  lambda : refine( 'test_unknown', '', cubic,
                                   [ ( 'A', 0, 1.0, None ) ],
                                   [ ( 0, 0, 0, 0, None ) ] ) )
    expect_error( 'bad input structure',
                  lambda : evaluate_query( [ 'sgsym', 'refine',
                                             'test_identity', 'RAWDATA', 'A' ],
                                           [ np.asarray( [ 0.0, 1.0 ] ) ] ) )
    v, _ = encode( cubic, [ ( 'A', 0, 1.0, None ), ( 'B', 1, 1.0, None ) ],
                   [ ( 0, 0, 0, 0, None ), ( 1, 0.5, 0.5, 0.5, None ) ] )
    expect_error( 'label count mismatch',
                  lambda : evaluate_query( [ 'sgsym', 'refine',
                                             'test_identity', 'RAWDATA', 'A' ],
                                           [ np.asarray( v, dtype=float ) ] ) )
    for descr, atoms, positions in (
            ( 'label with whitespace', [ ( 'A B', 0, 1.0, None ) ],
              [ ( 0, 0, 0, 0, None ) ] ),
            ( 'occupancy above 1', [ ( 'A', 0, 1.5, None ) ],
              [ ( 0, 0, 0, 0, None ) ] ),
            ( 'atom without positions', [ ( 'A', 0, 1.0, None ),
                                          ( 'B', 1, 1.0, None ) ],
              [ ( 0, 0, 0, 0, None ) ] ) ):
        expect_error( f'input {descr}',
                      lambda atoms = atoms, positions = positions :
                      refine( 'test_identity', '', cubic, atoms,
                              positions ) )

test_spglib()
test_infrastructure()
