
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

Internal implementation details for space group and symmetry utilities in
ncmat.py and cifutils.py (cell geometry, displacement tensors, symmetry
detection helpers).

"""

__all__ = []

import copy
import math
import numbers

from . import _stablemath as _nc_stablemath
from . import core as _nc_core

#Recurring arguments: cellsg is a dict with (at least) the cell parameters
#a,b,c,alpha,beta,gamma (Aa and degrees), and ustd a displacement tensor Ustd
#(cf. NCUijUtils.hh) as a dict with keys u11,u22,u33,u12,u13,u23.

def _lattice_params_to_vectors( a, b, c, alpha, beta, gamma ):
    if max(max(alpha,beta),gamma)<=math.pi:
        raise _nc_core.NCBadInput("angles are expected in degrees not radians")
    def _sincos( x ):
        return _nc_stablemath.sin_deg( x ), _nc_stablemath.cos_deg( x )
    _sa,ca = _sincos( alpha )
    sb,cb = _sincos( beta )
    sg,cg = _sincos( gamma )
    assert sg > 0.0
    vect_a = tuple( a*e for e in ( 1, 0.0, 0.0 ) )
    vect_b = tuple( b*e for e in ( cg, sg, 0.0 ) )
    ux = cb
    assert sg > 0.0
    assert sg*sg > 0.0
    uy = (ca-cb*cg)/sg
    uzsq = sb*sb - uy*uy#(x*x, not x**2 which uses libm pow)
    if uzsq < -1e-99:
        raise _nc_core.NCBadInput('Inconsistent cell parameters detected')
    vect_c = tuple( c*e for e in ( ux, uy, math.sqrt(max(0.0,uzsq)) ) )#sign of third component positive since we want the three vectors to form a right handed basis.
    return ( vect_a, vect_b, vect_c )

def _lattice_vectors_to_params( vect_a, vect_b, vect_c, as_dict = True ):
    def mag( v ):
        return math.sqrt( math.fsum(e*e for e in v) )
    def dot( v1,v2 ):
        return math.fsum(e1*e2 for e1,e2 in zip(v1,v2))
    def ang( v1,v2 ):
        return math.acos( dot(v1,v2)/(mag(v1)*mag(v2)) )*180/math.pi
    a,b,c = mag(vect_a), mag(vect_b), mag(vect_c)
    alpha,beta,gamma = ang(vect_b,vect_c), ang(vect_a,vect_c), ang(vect_a,vect_b)
    if as_dict:
        return { 'a': a, 'b': b, 'c': c,
                 'alpha': alpha, 'beta': beta, 'gamma': gamma }
    else:
        return a, b, c, alpha, beta, gamma

def _snap_lattice_params( params_dict, relative_tolerance = 1e-6 ):
    log = []
    p = copy.deepcopy(params_dict)
    def rd( x,y ):
        return abs(x-y)/(max(1e-300,abs(x)+abs(y)))
    super_tolerance = 1e-14#almost 64 bit FP prec
    assert relative_tolerance > super_tolerance
    def is_near( x,y ):
        return rd(x,y) < relative_tolerance
    def is_super_near( x,y ):
        return rd(x,y) < super_tolerance

    #"snap" b,c to a,b and angles to 45/60/90/120:
    for l1,l2 in (('a','b'),('a','c'),('b','c')):
        if is_near(p[l1],p[l2]):
            if not is_super_near(p[l1],p[l2]):
                log.append(f'Snapping lattice parameter {l2} to {l1} since it was very near.')
            p[l2] = p[l1]
    for commonangle in (45,60,90,120):
        for angname in ['alpha','beta','gamma']:
            if is_near(p[angname],commonangle):
                if not is_super_near(p[angname],commonangle):
                    log.append(f'Snapping lattice angle {angname} to {commonangle} since it was very near.')
                p[angname] = commonangle
    return log, p

def _cellparams_to_spglib_lattice( cellsg ):
    return _lattice_params_to_vectors( cellsg['a'], cellsg['b'], cellsg['c'],
                                       cellsg['alpha'], cellsg['beta'], cellsg['gamma'] )

def _uses_rhombohedral_axes( sgnumber, alpha ):
    #Rhombohedral (R) space groups in rhombohedral rather than hexagonal axes
    #(like usesRhombohedralAxes in NCSpaceGroup.hh):
    return ( int(sgnumber) in ( 146, 148, 155, 160, 161, 166, 167 )
             and alpha != 90 )

def _cellarg( cellsg ):
    #Returns the cell parameters of cellsg as one argument of the sgsym queries.
    return ','.join( repr( float( cellsg[k] ) )
                     for k in ( 'a', 'b', 'c', 'alpha', 'beta', 'gamma' ) )

def _sgspec( sgno, alpha ):
    #Returns the space group number sgno as a setting string for the sgsym
    #queries, e.g. "166" or "166:r" (rhombohedral axes, judged from the cell
    #angle alpha).
    return f'{sgno}:r' if _uses_rhombohedral_axes( sgno, alpha ) else str(sgno)

def _np_is_identity( m ):
    #nb: spglib transformation matrices can have tiny numerical noise
    return all( abs( m[i][j] - (1.0 if i==j else 0.0) ) < 1e-9
                for i in range(3) for j in range(3) )

def _fmt_fractional_coordinates( values, atol ):
    #Returns the texts for data files of the fractional coordinates values (in
    #[0,1)), written with the absolute tolerance atol (cf. the C++
    #SgFmt::fractionalCoordinate).
    from ._fmt import _hexdoubles, _strquery
    hx = _hexdoubles( values )
    if not hx:
        return []
    return _strquery( [ 'sgsym', 'fmtcoords', repr( float( atol ) ),
                        hx ] ).split( ' ' )

def _remap_fract_pos(x):
    x = float(x)
    if -1.0<=x<0.0:
        x += 1.0
    if 1.0<=x<2.0:
        x -= 1.0
    return 0.0 if x == 1.0 else x#(x+1.0 can round to 1.0)

def _unit_cell_point_dist( p1, p2 ):
    return math.sqrt( _unit_cell_point_distsq( p1, p2 ) )

def _unit_cell_point_distsq( p1, p2 ):
    #take into account unit cell periodicity, so e.g. (a,b,epsilon) and
    #(a,b,1.0-epsilon) are actually only 2*epsilon from each other, not
    #1.0-epsilon.
    def remap( x ):
        return x-math.floor(x)
    d = [ abs(remap(e1)-remap(e2)) for e1,e2 in zip(p1,p2)]
    return math.fsum( min(e,1.0-e)*min(e,1.0-e) for e in d )

#Keys of the CIF uij dicts:
_uij_keys = ( 'u11', 'u22', 'u33', 'u12', 'u13', 'u23' )

def _cell_metric( cellsg ):
    #Returns (g,recilen) for the cell cellsg: the metric tensor g as 3x3 nested
    #lists, and the reciprocal axis lengths.
    a, b, c = ( cellsg[k] for k in 'abc' )
    ca, cb, cg = ( _nc_stablemath.cos_deg( cellsg[k] )
                   for k in ('alpha','beta','gamma') )
    g = [ [ a*a, a*b*cg, a*c*cb ],
          [ a*b*cg, b*b, b*c*ca ],
          [ a*c*cb, b*c*ca, c*c ] ]
    #Reciprocal axis lengths from the diagonal of the inverse metric:
    #(x*x, not x**2 which uses libm pow, for cross-platform reproducibility):
    cof = [ g[1][1]*g[2][2] - g[1][2]*g[1][2],
            g[0][0]*g[2][2] - g[0][2]*g[0][2],
            g[0][0]*g[1][1] - g[0][1]*g[0][1] ]
    det = ( g[0][0]*cof[0] - g[0][1]*( g[0][1]*g[2][2] - g[1][2]*g[0][2] )
            + g[0][2]*( g[0][1]*g[1][2] - g[1][1]*g[0][2] ) )
    return g, [ math.sqrt( x / det ) for x in cof ]

def _ueq_from_ustd( ustd, cellsg ):
    #Returns Ueq = trace(Ucart)/3 of the tensor ustd in the cell cellsg.
    g, r = _cell_metric( cellsg )
    u = [ [ ustd['u11'], ustd['u12'], ustd['u13'] ],
          [ ustd['u12'], ustd['u22'], ustd['u23'] ],
          [ ustd['u13'], ustd['u23'], ustd['u33'] ] ]
    return math.fsum( u[i][j] * r[i] * r[j] * g[i][j]
                      for i in range(3) for j in range(3) ) / 3.0

def _rescale_ustd( ustd, ueq, target ):
    #Returns ustd, with Ueq=ueq, rescaled to Ueq=target (rounded once, cf.
    #_stablemath.scale). Returned unchanged if ueq==target (or ueq is not
    #positive, leaving the error for later).
    if not ueq > 0.0 or ueq == target:
        return ustd
    keys = list( ustd )
    return dict( zip( keys, _nc_stablemath.scale( [ ustd[k] for k in keys ],
                                                  target, ueq ) ) )

################################################################################
#Basis changes and displacement tensors. A transform is a pair (P,p) of numpy
#arrays acting on fractional coordinates as x' = P.x + p (as from spglib). A
#displacement tensor in fractional form, Ustar = N.Ustd.N with
#N=diag(a*,b*,c*), transforms as Ustar' = M.Ustar.M^T for both basis changes
#(M=P) and symmetry operations (M=R).

def _identity_transform():
    from ._numpy import _ensure_numpy
    np = _ensure_numpy()
    return np.identity( 3 ), np.zeros( 3 )

def _compose_transforms( t1, t2 ):
    #Returns the transform applying t1 and then t2.
    from ._numpy import _ensure_numpy
    np = _ensure_numpy()
    P1, p1 = ( np.asarray( e, dtype = float ) for e in t1 )
    P2, p2 = ( np.asarray( e, dtype = float ) for e in t2 )
    return np.dot( P2, P1 ), np.dot( P2, p1 ) + p2

def _transform_position( t, x ):
    #Returns the fractional position x mapped with the transform t (not
    #wrapped).
    from ._numpy import _ensure_numpy
    np = _ensure_numpy()
    return np.dot( t[0], np.asarray( x, dtype = float ) ) + t[1]

def _ustd_to_ustar( ustd, cellsg ):
    #Returns Ustar (3x3 numpy array) of the tensor ustd in the cell cellsg.
    from ._numpy import _ensure_numpy
    np = _ensure_numpy()
    _, r = _cell_metric( cellsg )
    u = np.array( [ [ ustd['u11'], ustd['u12'], ustd['u13'] ],
                    [ ustd['u12'], ustd['u22'], ustd['u23'] ],
                    [ ustd['u13'], ustd['u23'], ustd['u33'] ] ],
                  dtype = float )
    return np.outer( r, r ) * u

def _ustar_to_ustd( ustar, cellsg ):
    #Returns Ustd (as dict) of the tensor ustar in the cell cellsg.
    _, r = _cell_metric( cellsg )
    def f( i, j ):
        return float( ustar[i][j] ) / ( r[i] * r[j] )
    return { 'u11': f(0,0), 'u22': f(1,1), 'u33': f(2,2),
             'u12': f(0,1), 'u13': f(0,2), 'u23': f(1,2) }

def _transform_ustar( m, ustar ):
    #Returns m.ustar.m^T, for a basis change (m=P) or a symmetry operation
    #(m=R). Computed in rational arithmetic (cross-platform reproducible), with
    #the entries of m snapped to simple rationals (spglib gives them as
    #floats).
    from ._numpy import _ensure_numpy
    np = _ensure_numpy()
    sm = _nc_stablemath
    m = [ [ sm.snap_rational( float( v ) ) for v in row ] for row in m ]
    u = [ [ float( v ) for v in row ] for row in ustar ]
    return np.asarray( sm.transform_sym( m, u ), dtype = float )

def _transformed_ustd( R, ustd, ustar, cellsg ):
    #ustd transformed by the matrix R (symmetry operation or basis change),
    #computed from ustar, the same tensor as Ustar (None for no tensor).
    #Returns ustd unchanged for the identity (no round trip noise).
    if ustar is None or _np_is_identity( R ):
        return ustd
    return _ustar_to_ustd( _transform_ustar( R, ustar ), cellsg )

def _ucart_eigenvalues( ustar, cellsg ):
    #Returns the sorted eigenvalues of Ucart of the tensor ustar, i.e. of
    #ustar.G (G being the metric of cellsg). These do not depend on the basis.
    from ._numpy import _ensure_numpy
    np = _ensure_numpy()
    g, _ = _cell_metric( cellsg )
    ev = np.linalg.eigvals( np.dot( np.asarray( ustar, dtype = float ),
                                    np.asarray( g, dtype = float ) ) )
    return tuple( sorted( float( e.real ) for e in ev ) )

################################################################################
#Tolerances for symmetry detection and for merging site data (positions,
#displacements and occupancies). One relative tolerance, tol, applies to the
#site data and sets the position tolerance (spglib symprec) proportionally:

_TOL_DEFAULT = 1e-3
_TOL_SYMPREC_AT_DEFAULT = 0.01 #Aa (symprec for tol=_TOL_DEFAULT)
_TOL_MAX = 0.05 #max relative tolerance
_TOL_SYMPREC_MAX = 0.5 #Aa
#The largest tol must give the largest symprec:
assert abs( _TOL_SYMPREC_AT_DEFAULT * _TOL_MAX / _TOL_DEFAULT
            - _TOL_SYMPREC_MAX ) < 1e-12

def _resolve_tolerances( tol = None, *, tol_symprec = None, tol_uij = None,
                         tol_occu = None ):
    #Returns the tolerances as dict with keys symprec (positions, in Aa), uij
    #(displacements, uiso values included) and occu (occupancies). The latter
    #two are relative. Values not given follow from tol (default _TOL_DEFAULT):
    #uij=occu=tol, and symprec=0.01Aa*tol/_TOL_DEFAULT.
    def check( name, v, vmax, unit ):
        if isinstance( v, bool ) or not isinstance( v, numbers.Real ):
            raise _nc_core.NCBadInput( f'Invalid {name} value: {v!r} (must be'
                                       ' a number)' )
        v = float( v )
        if not ( math.isfinite( v ) and v > 0.0 ):
            raise _nc_core.NCBadInput( f'Invalid {name} value: {v!r} (must be'
                                       ' a positive finite number)' )
        if not v <= vmax:
            raise _nc_core.NCBadInput( f'Invalid {name} value: {v!r} (must'
                                       f' not exceed {vmax:g}{unit})' )
        return v
    def rel( name, v, default ):
        return default if v is None else check( name, v, _TOL_MAX, '' )
    tol = rel( 'tol', tol, _TOL_DEFAULT )
    return { 'symprec': ( _TOL_SYMPREC_AT_DEFAULT * ( tol / _TOL_DEFAULT )
                          if tol_symprec is None
                          else check( 'tol_symprec', tol_symprec,
                                      _TOL_SYMPREC_MAX, 'Aa' ) ),
             'uij': rel( 'tol_uij', tol_uij, tol ),
             'occu': rel( 'tol_occu', tol_occu, tol ) }

def _relclose( a, b, tol ):
    return abs( a - b ) <= tol * max( abs( a ), abs( b ) )

def _eigclose( e1, e2, tol ):
    #Whether the sorted tensor eigenvalues e1 and e2 agree within the tolerance
    #tol, relative to the largest of them.
    scale = max( max( abs( x ) for x in e1 ), max( abs( x ) for x in e2 ) )
    return all( abs( x1 - x2 ) <= tol * scale for x1, x2 in zip( e1, e2 ) )

def _group_indices( items, same ):
    #Partitions items into groups whose items are the same according to
    #same(a,b), and returns the group index (0,1,2,... by first appearance) of
    #each item. An item joins the first group whose first item is the same as
    #it, so groups do not drift through chains of near-equal items.
    reps, res = [], []
    for it in items:
        for i, r in enumerate( reps ):
            if same( r, it ):
                res.append( i )
                break
        else:
            res.append( len( reps ) )
            reps.append( it )
    return res

################################################################################
#Orbits of sites with symmetry detection based on positions and site data.

def _periodic_distsq_fn( lattice ):
    #Returns a function giving the squared Cartesian distance between two
    #fractional positions, using the nearest periodic image along each axis
    #(lattice: numpy array with the cell vectors as rows).
    from ._numpy import _ensure_numpy
    np = _ensure_numpy()
    def distsq( x, y ):
        d = np.asarray( x, dtype = float ) - np.asarray( y, dtype = float )
        d = np.dot( lattice.T, d - np.round( d ) )
        return float( np.dot( d, d ) )
    return distsq

class SymSite:
    #A site for the symmetry detection. Only sites with equal keys (hashable,
    #e.g. the composition) can be equivalent. pos are fractional coordinates,
    #occu, uiso and ustd are optional (None), and tag is anything the caller
    #needs back (e.g. a source index), copied as is.
    __slots__ = ( 'key', 'occu', 'pos', 'tag', 'uiso', 'ustd' )
    def __init__( self, *, key, pos, occu = None, uiso = None, ustd = None,
                  tag = None ):
        self.key, self.pos, self.occu = key, pos, occu
        self.uiso, self.ustd, self.tag = uiso, ustd, tag
    def copy( self, **changes ):
        d = { k: getattr( self, k ) for k in self.__slots__ }
        d.update( changes )
        return SymSite( **d )

def _parse_xyz_op( op ):
    #Returns (R,t): the rotation R (3x3 numpy array) and translation t of the
    #symmetry operation op in the form produced by NCrystal (e.g.
    #"-y+1/2,x-y,z+1/3").
    from fractions import Fraction

    from ._numpy import _ensure_numpy
    np = _ensure_numpy()
    R, t = np.zeros( ( 3, 3 ) ), np.zeros( 3 )
    comps = op.replace( ' ', '' ).split( ',' )
    if len( comps ) != 3:
        raise _nc_core.NCBadInput( f'Invalid symmetry operation: "{op}"' )
    for i, comp in enumerate( comps ):
        for term in comp.replace( '-', '+-' ).split( '+' ):
            if not term:
                continue
            sign = -1.0 if term.startswith( '-' ) else 1.0
            term = term.lstrip( '-' )
            if term in ( 'x', 'y', 'z' ):
                R[i][ 'xyz'.index( term ) ] += sign
            else:
                t[i] += sign * float( Fraction( term ) )
    return R, t

def _expand_sites( str_ops_list, cellsg, sites ):
    #Returns sites expanded to all distinct positions under the symmetry
    #operations str_ops_list (strings like "-y+1/2,x-y,z+1/3"), pos and ustd
    #transformed.
    from ._numpy import _ensure_numpy
    np = _ensure_numpy()
    ops = [ _parse_xyz_op( o ) for o in str_ops_list ]
    res = []
    for s in sites:
        assert isinstance( s, SymSite )
        x0 = np.asarray( s.pos, dtype = float )
        ustar = _ustd_to_ustar( s.ustd, cellsg ) if s.ustd else None
        found = []
        for R, t in ops:
            x = ( np.dot( R, x0 ) + t ) % 1.0
            if any( _unit_cell_point_distsq( x, f ) < 1e-12 for f in found ):
                continue
            found.append( x )
            res.append( s.copy(
                pos = tuple( _remap_fract_pos( v ) for v in x ),
                ustd = _transformed_ustd( R, s.ustd, ustar, cellsg ) ) )
    return res

