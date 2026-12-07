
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

"""

Internal implementation of structure refinement with the third-party spglib
module. This is the only place where spglib is used.

"""

__all__ = []

import copy
import math

from . import core as _nc_core
from ._sgsymimpl import (
    SymSite,
    _cellarg,
    _cellparams_to_spglib_lattice,
    _compose_transforms,
    _identity_transform,
    _lattice_vectors_to_params,
    _linked_groups,
    _np_is_identity,
    _periodic_distsq_fn,
    _rational_matrix,
    _remap_fract_pos,
    _sgspec,
    _snap_lattice_params,
    _snap_matrix,
    _transform_position,
    _transform_ustar,
    _transform_ustar_rational,
    _ucart_eigenvalues,
    _unit_cell_point_distsq,
    _ustar_to_ustd,
    _ustd_to_ustar,
)


def _reldiff_cellparams( c1, c2 ):
    #Returns the largest relative difference of a,b,c,alpha,beta,gamma in the
    #cellsg dicts c1 and c2.
    def rd( x,y ):
        return abs(x-y)/(max(1e-300,abs(x)+abs(y)))
    def rdf( s ):
        return rd(c1[s],c2[s])
    return max( rdf(s) for s in ('a','b','c','alpha','beta','gamma') )

def _nearest_distsq_fn( points ):
    #Function giving the smallest squared distance (cf.
    #_unit_cell_point_distsq) from a point to the points, exactly. Many points
    #are binned into a periodic grid of n^3 cells, so usually only the 27
    #cells around the point are searched: a point within distance 0.99/n is
    #in one of them (with a margin for rounding errors).
    #(the points remapped to [0,1] once, with the same arithmetic as in
    #_unit_cell_point_distsq, so results are identical):
    def remap( p ):
        return tuple( x - math.floor( x ) for x in p )
    fsum = math.fsum
    def dsq_remapped( pr, qr ):
        a, b, c = abs( pr[0] - qr[0] ), abs( pr[1] - qr[1] ), abs( pr[2] - qr[2] )
        a, b, c = min( a, 1.0 - a ), min( b, 1.0 - b ), min( c, 1.0 - c )
        return fsum( ( a * a, b * b, c * c ) )
    allr = [ remap( q ) for q in points ]
    if len( points ) < 64:
        def nearest_scan( p ):
            pr = remap( p )
            return min( dsq_remapped( pr, qr ) for qr in allr )
        return nearest_scan
    n = max( 3, int( len( points ) ** ( 1.0 / 3.0 ) ) )
    def cell( x ):
        return min( n - 1, int( ( x - math.floor( x ) ) * n ) )
    grid = {}
    for q, qr in zip( points, allr ):
        grid.setdefault( tuple( cell( x ) for x in q ), [] ).append( qr )
    near = ( -1, 0, 1 )
    dsqlim = ( 0.99 / n ) ** 2
    def nearest( p ):
        c = [ cell( x ) for x in p ]
        pr = remap( p )
        dsq = None
        for i in near:
            for j in near:
                for k in near:
                    for qr in grid.get( ( ( c[0] + i ) % n, ( c[1] + j ) % n,
                                          ( c[2] + k ) % n ), () ):
                        d = dsq_remapped( pr, qr )
                        if dsq is None or d < dsq:
                            dsq = d
        if dsq is not None and dsq <= dsqlim:
            return dsq
        return min( dsq_remapped( pr, qr ) for qr in allr )
    return nearest

def _reldiff_atompos( spglib_cell1, spglib_cell2 ):
    #input in spglib cell format, returns largest dist between positions, or
    #None if not the same type+number of atoms. A common translation of all
    #positions (i.e. a different choice of origin, which is arbitrary for
    #e.g. P1 or polar space groups) is not considered a difference.

    for c in ( spglib_cell1, spglib_cell2 ):
        assert c is not None
        assert len(c) >= 3
        assert c[0] is not None
    _,allpos1,idxlist1 = spglib_cell1
    _,allpos2,idxlist2 = spglib_cell2
    assert len(idxlist1) == len(allpos1)
    assert len(idxlist2) == len(allpos2)
    if sorted(idxlist1) != sorted(idxlist2) or len(idxlist1)!=len(idxlist2):
        return None

    def calc_maxdistsq( l1, nearest, shift, abort_above ):
        #Max over l1 (shifted) of the squared distance to the nearest point
        #(cf. _nearest_distsq_fn). Returns None as soon as it is known to be
        #at least abort_above (so it can not improve on it).
        distsqmax = 0.0
        for e1 in l1:
            e1 = ( e1[0]+shift[0], e1[1]+shift[1], e1[2]+shift[2] )
            dsqmin_e1 = nearest( e1 )
            if abort_above is not None and dsqmin_e1 >= abort_above:
                return None
            distsqmax = max( dsqmin_e1, distsqmax )
        return distsqmax

    bytype = {}
    for idx in sorted(set(idxlist1)):
        bytype[idx] = tuple( [ tuple(float(x) for x in p)
                               for i,p in zip(idxlist,allpos) if i == idx ]
                             for idxlist, allpos in ( (idxlist1,allpos1),
                                                      (idxlist2,allpos2) ) )
    #Candidate shifts: those mapping one atom of the least abundant type onto
    #an atom of the same type:
    l1r, l2r = min( bytype.values(), key = lambda ll : len(ll[0]) )
    nearest = { idx: _nearest_distsq_fn( ll[1] )
                for idx, ll in bytype.items() }
    best = None
    #(the nearest candidate first, usually giving a small best early, so the
    #others are abandoned quickly):
    for q in sorted( l2r, key = lambda q : _unit_cell_point_distsq( l1r[0],
                                                                    q ) ):
        shift = tuple( e2-e1 for e1,e2 in zip(l1r[0],q) )
        worst = 0.0
        for idx, ( l1, _ ) in bytype.items():
            d = calc_maxdistsq( l1, nearest[idx], shift, best )
            if d is None:
                break
            worst = max( worst, d )
        else:
            if best is None or worst < best:
                best = worst
    return math.sqrt(best) if best is not None else None

def _spglib_dataset_get( ds, k ):
    #Field of an spglib dataset (an object, or a dict for spglib<2.5):
    return getattr( ds, k ) if hasattr( ds, k ) else ds[k]

def _spglib_std_transform( ds ):
    #Get the transformation (P,p,centring translations) used by spglib to
    #standardise a cell (x_std = P.x + p), from its spglib dataset ds, or None
    #if it can not be handled. For a supercell of the standard cell as input
    #(e.g. a centred cell in P 1), the centring translations are just (0,0,0),
    #and the images of the input atoms coincide in pairs, triplets, etc.
    from itertools import product as itertools_product

    from ._numpy import _ensure_numpy
    np = _ensure_numpy()
    def get( k ):
        return _spglib_dataset_get( ds, k )
    P = np.asarray( get('transformation_matrix'), dtype = float )
    p = np.asarray( get('origin_shift'), dtype = float )
    detinv = abs( np.linalg.det( np.linalg.inv( P ) ) )
    ncentr = round( detinv )
    if ncentr < 1 or abs( detinv - ncentr ) > 1e-6:
        nsuper = round( 1.0 / detinv )
        if nsuper < 2 or abs( 1.0 / detinv - nsuper ) > 1e-6:
            return None
        return P, p, [ np.zeros( 3 ) ]
    #Lattice points of the input lattice inside the standard cell:
    centr = []
    for n in itertools_product( range(ncentr), repeat = 3 ):
        t = np.dot( P, np.asarray(n,dtype=float) ) % 1.0
        if not any( _unit_cell_point_distsq(t,c) < 1e-12 for c in centr ):
            centr.append( t )
    if len(centr) != ncentr:
        return None
    return P, p, centr

def _spglib_apply_std_transform( spglib_cell, transform ):
    #Express cell in the basis and origin given by the transformation.
    from ._numpy import _ensure_numpy
    np = _ensure_numpy()
    P, p, centr = transform
    lattice, positions, types = spglib_cell
    #(the images of a supercell coinciding within 1e-3 are kept once):
    dedup = abs( np.linalg.det( P ) ) > 1.5
    pos, typ = [], []
    #(duplicates, within a distance of 1e-3, found in a grid of cells of that
    #width, keyed by type and cell):
    ngrid = 1000
    grid = {}
    def cellof( xt ):
        return tuple( int( e * ngrid ) % ngrid for e in xt )
    def isdup( xt, i ):
        c = cellof( xt )
        for d0 in ( -1, 0, 1 ):
            for d1 in ( -1, 0, 1 ):
                for d2 in ( -1, 0, 1 ):
                    key = ( i, ( c[0] + d0 ) % ngrid, ( c[1] + d1 ) % ngrid,
                            ( c[2] + d2 ) % ngrid )
                    for k in grid.get( key, () ):
                        if _unit_cell_point_distsq( xt, pos[k] ) < 1e-6:
                            return True
        return False
    for x, i in zip( positions, types ):
        xs = np.dot( P, np.asarray( x, dtype = float ) ) + p
        for t in centr:
            xt = tuple( float(e) for e in (xs+t) % 1.0 )
            if dedup and isdup( xt, i ):
                continue
            grid.setdefault( ( i, *cellof( xt ) ), [] ).append( len( pos ) )
            pos.append( xt )
            typ.append( i )
    lattice_std = np.dot( np.linalg.inv( P ).T,
                          np.asarray( lattice, dtype = float ) )
    return lattice_std, pos, typ

def _import_for_refiner( refiner, *, sysexit = False ):
    #Imports spglib if refiner selects the "spglib" refiner, so a missing
    #spglib gives an ImportError (or SystemExit) rather than an error from
    #inside the refiner:
    if str( refiner ).strip() == 'spglib':
        _import_spglib( sysexit = sysexit )

def _import_spglib( *, sysexit = False ):
    from ._imports import import_optional
    spglib = import_optional( 'spglib', sysexit = sysexit,
                              purpose = 'to refine crystal structures' )
    if hasattr(spglib,'spglib'):
        #spglib version < 2.7
        return spglib.spglib
    if hasattr(spglib,'OLD_ERROR_HANDLING'):
        #For version 2.7 (and likely not later), we can avoid a deprecation
        #warning by this trick:
        try:
            import spglib.error
            spglib.error.OLD_ERROR_HANDLING = False
        except (ImportError,AttributeError):
            pass
    return spglib

def _spglib_call( fctname, *args, **kwargs ):
    #Call an spglib function. Versions >= 2.7 raise their own exceptions for
    #unusable structures (e.g. "too close distance between atoms"), older
    #versions return None (handled by the callers):
    try:
        return getattr( _import_spglib(), fctname )( *args, **kwargs )
    except Exception as e:
        if type( e ).__module__.split( '.' )[0] != 'spglib':
            raise
        reason = str( e ).strip().rstrip( ':' ) or type( e ).__name__
        raise _nc_core.NCBadInput( 'spglib could not analyse the crystal'
                                   f' structure ({reason})' ) from e

def _spglib_extractsg( spglib_symdata ):
    sd = spglib_symdata
    sgno = ( sd.number
             if hasattr(sd,'number')
             else sd['number'] )
    sgsymb_hermann_mauguin = ( sd.international
                               if hasattr(sd,'international')
                               else sd['international'] )
    c = ( sd.choice
          if hasattr(sd,'choice')
          else sd.get('choice',None))
    if c:
        sgsymb_hermann_mauguin += f':{c}'
    return sgno, sgsymb_hermann_mauguin

def _spglib_refine_cell( spglib_cell, symprec = 0.01 ):
    assert spglib_cell
    p_orig = _lattice_vectors_to_params( *spglib_cell[0], as_dict = True )

    warnings, msgs = [], []
    trackinfo = { 'cell' : spglib_cell, 'same_basis' : True,
                  'transform' : None }
    refined_cell, symdata = _impl_spglib_refine_cell( spglib_cell,
                                                      symprec=symprec,
                                                      warnings=warnings,
                                                      msgs=msgs,
                                                      trackinfo = trackinfo )

    #check difference from first to final, to warn/msg about corrections
    #(comparing in the same basis, since spglib might transform the cell):
    p_final = _lattice_vectors_to_params( *refined_cell[0], as_dict = True )
    _,p_final = _snap_lattice_params( p_final )
    #Rounded, since spglib results differ in the last bits between platforms:
    p_final = { k : float( f'{v:.12g}' ) for k, v in p_final.items() }
    sgno, sgsymb_hm = _spglib_extractsg( symdata )
    cell_cmp, same_basis = trackinfo['cell'], trackinfo['same_basis']
    if cell_cmp is None:
        cell_cmp = spglib_cell#could not track, compare as-is
    else:
        p_orig = _lattice_vectors_to_params( *cell_cmp[0], as_dict = True )
    rdl = _reldiff_cellparams( p_orig, p_final )
    rda = _reldiff_atompos( cell_cmp, refined_cell )
    rd = None if (rdl is None or rda is None) else max(rdl,rda)
    #Anisotropic properties refer to the original axes:
    discard_aniso = not same_basis
    if not same_basis:
        msgs.append('Unit cell was transformed to the'
                    ' standard setting by spglib')
    if rd is None or rd > 1e-2:
        discard_aniso = True
        _ = ( 'possibly due to conversion from primitive cell'
              if rd is None else f'at the {100.0*rd:g}% level' )
        warnings.append(f'Structure received major corrections by spglib ({_})')
    elif rd > 1e-6:
        warnings.append('Structure received minor corrections by '
                        f'spglib (at the {100.0*rd:g}% level)')
    else:
        msgs.append('Self-consistency of structure was verified by spglib')

    #remove all but the last of any kind of error message (otherwise we might
    #get many repetitions of 'snapping b=a' kind of messages, due to the
    #recursion).

    warnrev = []
    for w in warnings[::-1]:
        if w not in warnrev:
            warnrev.append(w)
    warnings = warnrev[::-1]

    return { 'refined_cell': refined_cell,
             'cellparams_snapped': p_final,
             'sgno': sgno,
             'sgsymb_hm': sgsymb_hm,
             'warnings': warnings,
             'msgs': msgs,
             'can_keep_anisotropic_properties': not discard_aniso,
             'reldiff' : rd,
             'transform' : trackinfo['transform'] }

def _impl_spglib_refine_cell( spglib_cell, *, symprec, warnings, msgs,
                              trackinfo, nrepeat = 0, sgno_in = None,
                              ds_in = None ):
    #trackinfo['cell'] is the original cell, which is transformed along with
    #spglib_cell (so it can be compared with the final cell in the same basis),
    #and trackinfo['transform'] the total (P,p) applied to it so far. sgno_in
    #is the space group number of spglib_cell (None if not known), and ds_in
    #its spglib dataset (None if not known).
    orig_cell = spglib_cell
    ds = ds_in
    if ds is None:
        ds = _spglib_call( 'get_symmetry_dataset', copy.deepcopy( orig_cell ),
                           symprec = symprec )
        if not ds:
            #(spglib<2.7 returns None instead of raising)
            raise _nc_core.NCBadInput( 'spglib could not analyse the crystal'
                                       ' structure' )
    if trackinfo['cell'] is not None:
        tr = _spglib_std_transform( ds )
        if tr is None:
            trackinfo['cell'] = None
            trackinfo['transform'] = None
        else:
            trackinfo['cell'] = _spglib_apply_std_transform( trackinfo['cell'],
                                                             tr )
            t0 = trackinfo['transform'] or _identity_transform()
            trackinfo['transform'] = _compose_transforms( t0, tr[:2] )
            trackinfo['same_basis'] = ( trackinfo['same_basis']
                                        and _np_is_identity( tr[0] ) )

    #The standardised cell (as from spglib's standardize_cell, which copies
    #these fields of the dataset):
    from ._numpy import _ensure_numpy
    np = _ensure_numpy()
    refined_cell = tuple( np.array( _spglib_dataset_get( ds, k ), dtype = t )
                          for k, t in ( ( 'std_lattice', 'double' ),
                                        ( 'std_positions', 'double' ),
                                        ( 'std_types', 'intc' ) ) )

    p = _lattice_vectors_to_params( *refined_cell[0], as_dict = True )

    snaplog, p = _snap_lattice_params( p )
    if snaplog or nrepeat == 0:
        warnings += snaplog[:]
        refined_cell = tuple( [ _cellparams_to_spglib_lattice( p ) ]
                              + list( refined_cell[1:] ) )

    #The symmetry of the returned cell, which can be higher than the one it
    #was standardised to (idealised positions can have more symmetry):
    symdata = _spglib_call( 'get_symmetry_dataset',
                            copy.deepcopy( refined_cell ), symprec = symprec )
    if not symdata:
        raise _nc_core.NCBadInput( 'spglib could not analyse the crystal'
                                   ' structure' )
    sgno = _spglib_extractsg( symdata )[0]

    #Refine again if this was the first try, if we snapped some parameter
    #(e.g. alpha=89.99999 -> alpha=90.0), or if the symmetry changed:
    if ( snaplog or nrepeat == 0 or sgno != sgno_in ) and nrepeat <= 3:
        return _impl_spglib_refine_cell( refined_cell,
                                         symprec = symprec,
                                         warnings=warnings,
                                         msgs=msgs,
                                         trackinfo = trackinfo,
                                         nrepeat = nrepeat + 1,
                                         sgno_in = sgno, ds_in = symdata )

    return refined_cell, symdata

def _find_site_orbits( cellsg, sites, tols, source = None ):
    #Orbits of the sites (SymSite objects, one per position) under the symmetry
    #found by spglib, in the basis of the cell cellsg. Sites are only
    #equivalent if their keys are equal and their occupancies, uiso values and
    #tensor eigenvalues agree within tols (dict from _resolve_tolerances), as
    #grouped by _linked_groups. source: optional list with the source (e.g. the
    #CIF site) of each site, sites of the same source being grouped as one
    #(by the values of the first).
    #Returns dict with the space group number 'sgno', the 'types' (type index
    #of each site, equal for sites considered equivalent), and the 'orbits' as
    #list of dicts with 'members' (site indices, the first being the
    #representative) and 'aniso_ok' (False if a tensor is not the symmetry
    #image of the representative tensor within tols['uij'], None if the orbit
    #has no tensors).
    from ._numpy import _ensure_numpy
    np = _ensure_numpy()
    lattice = np.asarray( _cellparams_to_spglib_lattice( cellsg ),
                          dtype = float )
    assert all( isinstance( s, SymSite ) for s in sites )
    ufrac = [ ( _ustd_to_ustar( s.ustd, cellsg ) if s.ustd else None )
              for s in sites ]
    eigs = [ ( _ucart_eigenvalues( u, cellsg ) if u is not None else None )
             for u in ufrac ]
    tu, to = tols['uij'], tols['occu']
    #Representative site of each source:
    src = source if source is not None else range( len( sites ) )
    first = {}
    for i, e in enumerate( src ):
        first.setdefault( e, i )
    r = list( first.values() )
    def absval( x ):
        return None if x is None else abs( x )
    occu = [ sites[i].occu for i in r ]
    uiso = [ sites[i].uiso for i in r ]
    reigs = [ eigs[i] for i in r ]
    #(tensor eigenvalues are compared relative to the largest of them):
    eigscale = [ ( None if e is None else max( abs( x ) for x in e ) )
                 for e in reigs ]
    variables = [ ( occu, [ absval( x ) for x in occu ], to ),
                  ( uiso, [ absval( x ) for x in uiso ], tu ) ]
    for k in range( 3 ):
        variables.append( ( [ ( None if e is None else e[k] ) for e in reigs ],
                            eigscale, tu ) )
    rtypes = _linked_groups(
        [ ( sites[i].key, sites[i].occu is None, sites[i].uiso is None,
            eigs[i] is None ) for i in r ],
        variables )
    rindex = { e: k for k, e in enumerate( first ) }
    types = [ rtypes[ rindex[e] ] for e in src ]
    positions = [ tuple( float( x ) for x in s.pos ) for s in sites ]
    ds = _spglib_call( 'get_symmetry_dataset', ( lattice, positions, types ),
                       symprec = tols['symprec'] )
    if not ds:
        #(spglib<2.7 returns None instead of raising)
        raise _nc_core.NCBadInput( 'spglib could not analyse the crystal'
                                   ' structure' )
    def get( k ):
        return getattr( ds, k ) if hasattr( ds, k ) else ds[k]
    rots = np.asarray( get('rotations'), dtype = float )
    trans = np.asarray( get('translations'), dtype = float )
    orbits = {}
    for i, e in enumerate( get('equivalent_atoms') ):
        orbits.setdefault( int( e ), [] ).append( i )
    orbitlist = sorted( orbits.values(), key = lambda m : m[0] )
    snapped = {}#rotations snapped to rationals, by index
    dsqlim = 4.0 * tols['symprec'] * tols['symprec']
    def within( r, ur, i, images ):
        #Whether tensor i is an image of tensor r (ur: as from
        #_rational_matrix) under an operation mapping position r onto
        #position i, within tu. The deviation is the largest (absolute)
        #Cartesian eigenvalue of the difference relative to the largest
        #eigenvalue of tensor r. Basis independent, and bounding the
        #eigenvalue differences.
        scale = max( abs( e ) for e in eigs[r] )
        def dev( k ):
            if k not in snapped:
                snapped[k] = _snap_matrix( rots[k] )
            d = _transform_ustar_rational( snapped[k], ur ) - ufrac[i]
            return max( abs( e ) for e in _ucart_eigenvalues( d, cellsg ) )
        #Squared Cartesian distances of the images (of position r under all
        #operations) to position i, using the nearest periodic images:
        d = images - np.asarray( positions[i], dtype = float )
        d = np.dot( d - np.round( d ), lattice )
        dsq = np.einsum( 'ij,ij->i', d, d )
        near = np.flatnonzero( dsq <= dsqlim )
        for k in near:
            if dev( int( k ) ) / scale <= tu:
                return True
        #Should not happen, but use the nearest image just in case:
        return not len( near ) and dev( int( np.argmin( dsq ) ) ) / scale <= tu
    res = []
    for members in orbitlist:
        r = members[0]
        aniso_ok = None
        if ufrac[r] is not None:
            ur = _rational_matrix( ufrac[r] )
            images = np.dot( rots, np.asarray( positions[r], dtype = float ) )
            images += trans
            aniso_ok = all( within( r, ur, i, images ) for i in members[1:] )
        res.append( { 'members': members, 'aniso_ok': aniso_ok } )
    return { 'sgno': int( get('number') ), 'orbits': res, 'types': types }

def _refine_sites( cellsg, sites, tols, source = None ):
    #Refine a structure with site data (sites as SymSite objects, one per
    #position, with source as in _find_site_orbits) with spglib. Returns dict
    #with the refined cell parameters ('cellsg', with 'spacegroup' number),
    #spglib messages ('warnings',
    #'msgs'), the space group symbol ('sgsymb_hm'), all refined positions
    #('allpos' as (site index of type representative, pos)), the site 'types'
    #(cf. _find_site_orbits), and one entry per orbit in 'sites': dicts with
    #the representative 'index', the 'members' (site indices), its refined
    #'pos', and the 'aniso' tensor mapped to the refined cell (None if the
    #orbit has no tensors, or if they failed the orientation check, as
    #indicated by 'aniso_dropped'). The 'sites' are None if spglib's basis
    #change could not be tracked.
    from ._numpy import _ensure_numpy
    np = _ensure_numpy()
    orb = _find_site_orbits( cellsg, sites, tols, source )
    types = orb['types']
    lattice = _cellparams_to_spglib_lattice( cellsg )
    cell = ( lattice, [ tuple( float( v ) for v in s.pos ) for s in sites ],
             types )
    d = _spglib_refine_cell( cell, symprec = tols['symprec'] )
    newcell = dict( d['cellparams_snapped'] )
    newcell['spacegroup'] = d['sgno']
    tr = d['transform']
    newlatt = np.asarray( _cellparams_to_spglib_lattice( newcell ),
                          dtype = float )
    refpos = list( zip( d['refined_cell'][1], d['refined_cell'][2] ) )
    distsq = _periodic_distsq_fn( newlatt )
    #Representative index of each type (orbits might share a type, but then
    #their positions differ, which is used below):
    type2rep = {}
    for o in orb['orbits']:
        type2rep.setdefault( types[ o['members'][0] ], o['members'][0] )
    allpos = [ ( type2rep[ typ ], tuple( _remap_fract_pos( v ) for v in x ) )
               for x, typ in refpos ]
    if tr is None:
        return { 'cellsg': newcell, 'sgsymb_hm': d['sgsymb_hm'],
                 'warnings': d['warnings'], 'msgs': d['msgs'],
                 'allpos': allpos, 'types': types, 'sites': None }
    res = []
    for o in orb['orbits']:
        r = o['members'][0]
        #The refined position of the representative is the one of its type
        #nearest to its transformed input position:
        xr = _transform_position( tr, sites[r].pos )
        cands = [ x for x, typ in refpos if typ == types[r] ]
        pos = min( cands, key = lambda x : distsq( x, xr ) )
        e = { 'index': r, 'members': o['members'],
              'pos': tuple( _remap_fract_pos( v ) for v in pos ),
              'aniso': None, 'aniso_dropped': o['aniso_ok'] is False }
        if o['aniso_ok'] and _np_is_identity( tr[0] ):
            e['aniso'] = dict( sites[r].ustd )
        elif o['aniso_ok']:
            ustar = _transform_ustar( tr[0], _ustd_to_ustar( sites[r].ustd,
                                                            cellsg ) )
            #(snapped to the site symmetry when written by NCMATComposer):
            e['aniso'] = _ustar_to_ustd( ustar, newcell )
        res.append( e )
    return { 'cellsg': newcell, 'sgsymb_hm': d['sgsymb_hm'],
             'warnings': d['warnings'], 'msgs': d['msgs'],
             'allpos': allpos, 'types': types, 'sites': res }

################################################################################
#The structure refinement function registered as "spglib" (cf.
#NCStructRefiner.hh). Input structures are dicts with the same fields as
#RefinableStructure: 'setting' (setting index or None), 'cell' (dict with a,
#b, c, alpha, beta, gamma), 'atoms' (dicts with 'label', 'tag', 'occupancy'
#and 'uiso') and 'positions' (dicts with 'atom_idx', 'xyz' and 'uij'). Results
#are dicts with the same fields as RefinementResult: 'setting', 'cell',
#'sites' (dicts with 'position', 'multiplicity', 'uij' and 'source_atoms') and
#'warnings'.

_option_defaults = { 'tol_symprec': None, 'tol_uij': None, 'tol_occu': None,
                     'permissive': False, 'quiet': False }

def _parse_options( options ):
    #Options string like "tol_uij=1e-3;permissive=1" as a dict:
    res = dict( _option_defaults )
    for e in options.split( ';' ):
        if not e.strip():
            continue
        k, sep, v = ( x.strip() for x in e.partition( '=' ) )
        if not sep or k not in res:
            raise _nc_core.NCBadInput( 'Invalid spglib refinement option:'
                                       f' "{e}"' )
        try:
            if k in ( 'permissive', 'quiet' ):
                if v not in ( '0', '1' ):
                    raise ValueError()
                res[k] = ( v == '1' )
            else:
                res[k] = float( v )
        except ValueError as exc:
            raise _nc_core.NCBadInput( 'Invalid value of spglib refinement'
                                       f' option: "{e}"' ) from exc
    return res

def _settingidx( setting ):
    from .misc import evaluate_query
    return evaluate_query( [ 'sgsym', 'info', 'strict',
                             setting ] )['settingidx']

def _query_sites( setting, cell, entries ):
    #The ["sgsym","sites",...] query of entries (label, xyz, occupancy) in the
    #cell (dict), with the setting parsed in relaxed mode:
    from .misc import evaluate_query
    def fmt( lbl, xyz, occu ):
        return ','.join( [ lbl ] + [ repr( float( v ) )
                                     for v in tuple( xyz ) + ( occu, ) ] )
    return evaluate_query( [ 'sgsym', 'sites', 'relaxed', setting, 'lenient',
                             'RAWDATA', _cellarg( cell ), 'RAWDATA',
                             '@'.join( fmt( *e ) for e in entries ) ] )

def refine_structure( structure, options ):
    from collections import Counter

    from ._common import infomsg
    from ._sgsymimpl import _resolve_tolerances, _uij_keys
    opts = _parse_options( options )
    tols = _resolve_tolerances( tol_symprec = opts['tol_symprec'],
                                tol_uij = opts['tol_uij'],
                                tol_occu = opts['tol_occu'] )
    atoms, positions = structure['atoms'], structure['positions']
    sites = []
    for p in positions:
        a = atoms[ p['atom_idx'] ]
        sites.append( SymSite( key = a['tag'], pos = p['xyz'],
                               occu = a['occupancy'], uiso = a['uiso'],
                               ustd = ( dict( zip( _uij_keys, p['uij'] ) )
                                        if p['uij'] else None ),
                               tag = p['atom_idx'] ) )
    r = _refine_sites( structure['cell'], sites, tols,
                       [ p['atom_idx'] for p in positions ] )
    if not opts['quiet']:
        for m in r['msgs']:
            infomsg( m )
    warnings = list( r['warnings'] )
    newcell = r['cellsg']
    types = r['types']
    #Input atoms of each type (of input sites considered equivalent), in order
    #of first appearance:
    type2src = {}
    for i, typ in enumerate( types ):
        src = type2src.setdefault( typ, [] )
        if sites[i].tag not in src:
            src.append( sites[i].tag )
    #The refined positions grouped into sites per type, in the setting of the
    #refined space group (also to check the orbits followed through the
    #refinement against):
    q = _query_sites( _sgspec( newcell['spacegroup'], newcell['alpha'] ),
                      newcell, [ ( f't{types[i]}', x, sites[i].occu )
                                 for i, x in r['allpos'] ] )
    res_sites, dropped = None, []
    tracked = r['sites']
    if tracked is not None and ( Counter( s['label'] for s in q['sites'] )
                                 == Counter( f't{types[e["index"]]}'
                                             for e in tracked ) ):
        #One site per orbit followed through the refinement, with the
        #multiplicity scaled by the change of the number of positions:
        nin, nref = len( sites ), len( r['allpos'] )
        res_sites = []
        for e in tracked:
            m, rem = divmod( len( e['members'] ) * nref, nin )
            if rem:
                raise _nc_core.NCLogicError( 'Inconsistent number of refined'
                                             ' positions' )
            if e['aniso_dropped']:
                dropped += [ atoms[ sites[i].tag ]['label']
                             for i in e['members'] ]
            src = []
            for i in e['members']:
                if sites[i].tag not in src:
                    src.append( sites[i].tag )
            res_sites.append( { 'position': e['pos'], 'multiplicity': m,
                                'uij': ( tuple( e['aniso'][k]
                                                for k in _uij_keys )
                                         if e['aniso'] else None ),
                                'source_atoms': src } )
    else:
        #The sites per type (the change of basis could not be followed, so
        #anisotropic displacements can not be kept):
        dropped = [ atoms[ s.tag ]['label'] for s in sites if s.ustd ]
        res_sites = [ { 'position': s['position'],
                        'multiplicity': s['multiplicity'], 'uij': None,
                        'source_atoms': type2src[ int( s['label'][1:] ) ] }
                      for s in q['sites'] ]
    if dropped:
        lbls = ', '.join( f'"{x}"' for x in sorted( set( dropped ) ) )
        reason = ( ' by the structure refinement with spglib, since those of'
                   ' symmetry equivalent sites are not symmetry images of each'
                   ' other, or the change of basis could not be followed' )
        if not opts['permissive']:
            raise _nc_core.NCBadInput( 'The anisotropic displacements of the'
                                       f' sites {lbls} can not be kept'
                                       + reason + ' (try permissive mode to'
                                       ' discard them)' )
        warnings.append( f'The anisotropic displacements of the sites {lbls}'
                         ' were discarded' + reason )
    return { 'setting': _settingidx( q['spacegroup_setting'] ),
             'cell': { k: newcell[k] for k in _cellkeys },
             'sites': res_sites, 'warnings': warnings }

_cellkeys = ( 'a', 'b', 'c', 'alpha', 'beta', 'gamma' )

def _structure_from_values( values, labels ):
    #Structure dict from its encoding as flat array (cf.
    #encodeRefinableStructure in NCStructRefiner.hh):
    it = iter( values )
    def nxt():
        return float( next( it ) )
    def uij():
        u = tuple( nxt() for _ in range( 6 ) )
        return u if any( u ) else None
    setting = int( nxt() ) or None
    cell = { k: nxt() for k in _cellkeys }
    atoms = []
    for i in range( int( nxt() ) ):
        atoms.append( { 'label': labels[i], 'tag': int( nxt() ),
                        'occupancy': nxt(), 'uiso': nxt() or None } )
    positions = []
    for _ in range( int( nxt() ) ):
        iatom = int( nxt() )
        xyz = ( nxt(), nxt(), nxt() )
        positions.append( { 'atom_idx': iatom, 'xyz': xyz, 'uij': uij() } )
    return { 'setting': setting, 'cell': cell, 'atoms': atoms,
             'positions': positions }

def _values_from_refined( res ):
    #Encoding of a refinement result as flat array (cf.
    #decodeRefinementResult in NCStructRefiner.hh):
    v = [ res['setting'] ] + [ res['cell'][k] for k in _cellkeys ]
    v.append( len( res['sites'] ) )
    for s in res['sites']:
        v += list( s['position'] ) + [ s['multiplicity'] ]
        v += list( s['uij'] ) if s['uij'] else [ 0.0 ] * 6
        v += [ len( s['source_atoms'] ) ] + list( s['source_atoms'] )
    return v

def _refiner_fct( values, options, labels ):
    try:
        _import_spglib()
    except ImportError as e:
        raise _nc_core.NCBadInput( 'The "spglib" structure refiner is not'
                                   f' available: {e}' ) from e
    res = refine_structure( _structure_from_values( values, labels ), options )
    return _values_from_refined( res ), res['warnings']
