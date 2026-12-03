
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

Internal implementation details for loading CIF data with the CIFLoader class
in cifutils.py, via the ["cif","crystal",...] query.

"""

__all__ = []

from . import _sgsymimpl as _nc_sgsymimpl


def cif_query( key, name, cifdata, *, quiet, dbid, options ):
    #The ["cif",key,...] query (key "crystal" or "ncmat", cf. NCCIFQuery.cc)
    #of the CIF text cifdata named name, with the cfg variable values in the
    #options dict: bools permissive and nomerge (absent for False), and str
    #values of the other variables (absent for the defaults, passed as
    #"_"+VALUE).
    from .misc import evaluate_query
    o = options
    unknown = set( o ) - { 'permissive', 'refiner', 'nomerge', 'spacegroup',
                           'tol_symprec', 'tol_uij', 'tol_occu', 'remap',
                           'uisotemp', 'atomdata', 'fallbackdt' }
    assert not unknown and ( key == 'ncmat' or not ( 'atomdata' in o
                                                     or 'fallbackdt' in o ) )
    def b( k ):
        v = o.get( k, False )
        assert isinstance( v, bool )
        return '1' if v else '0'
    def a( k ):
        if k not in o:
            return ''
        assert isinstance( o[k], str )
        return '_' + o[k]
    ncmat = [ a( 'atomdata' ), a( 'fallbackdt' ) ] if key == 'ncmat' else []
    return evaluate_query( [ 'cif', key, '1' if quiet else '0', dbid,
                             b( 'permissive' ), b( 'nomerge' ), 'RAWMODE',
                             a( 'refiner' ), a( 'spacegroup' ),
                             a( 'tol_symprec' ), a( 'tol_uij' ),
                             a( 'tol_occu' ), a( 'remap' ), a( 'uisotemp' ),
                             *ncmat, name or '', cifdata ] )

def crystal_query( cifsrc, cifdata, *, options, quiet ):
    #The ["cif","crystal",...] query of the CIF text cifdata from cifsrc, with
    #the option values in options (cf. load_options).
    dbid = ( f'codid::{int(cifsrc.codid)}' if cifsrc.codid
             else ( f'mpid::{int(cifsrc.mpid)}' if cifsrc.mpid else '' ) )
    return cif_query( 'crystal', cifsrc.name, cifdata, quiet = quiet,
                      dbid = dbid, options = options )

def _valarg( v ):
    #Query argument of a number (or of a string like "20C", unchanged).
    return v if isinstance( v, str ) else repr( float( v ) )

def load_options( *, permissive, refine_with_spglib, merge_equiv,
                  tol_symprec, tol_uij, tol_occu, override_spacegroup,
                  uiso_temperature ):
    #The option values (dict) of crystal_query for CIFLoader.__init__.
    o = { 'permissive': bool( permissive ), 'nomerge': not merge_equiv }
    for k, v in ( ( 'tol_symprec', tol_symprec ), ( 'tol_uij', tol_uij ),
                  ( 'tol_occu', tol_occu ),
                  ( 'uisotemp', uiso_temperature ) ):
        if v is not None:
            o[k] = _valarg( v )
    if override_spacegroup:
        o['spacegroup'] = str( override_spacegroup )
    if refine_with_spglib:
        from ._spglibrefine import register
        register()
        o['refiner'] = 'spglib'
    return o

def loader_fields( q ):
    #The CIFLoader fields (a dict) from the result q of crystal_query.
    from types import MappingProxyType

    from .misc import evaluate_query
    dict_ro = MappingProxyType
    sgs = _nc_sgsymimpl
    setting = q['setting']
    info = evaluate_query( [ 'sgsym', 'info', 'strict', setting ] )
    cellsg = dict( q['cell'] )
    cellsg['spacegroup'] = dict_ro( { 'number': int( setting.split(':')[0] ),
                                      'hm': info['hm'] } )
    sites = []
    for r in q['roles']:
        compos = tuple( ( fr, n ) for fr, n in r['composition'] )
        for s in r['sites']:
            sites.append( dict_ro( {
                'cif_labels': tuple( s['source_labels'] ),
                'composition': compos, 'occupancy': r['occupancy'],
                'position': tuple( s['position'] ),
                'multiplicity': s['multiplicity'], 'uiso': r['uiso'],
                'aniso': ( dict( zip( sgs._uij_keys, s['uij'] ) )
                           if s['uij'] else None ) } ) )
    md = dict( q['metadata'] )
    return { 'cellsg': dict_ro( cellsg ), 'sites': tuple( sites ),
             'cifdescr': q['description'],
             'actual_codid': int( md['cod_id'] ) if 'cod_id' in md else None,
             'actual_mpid': int( md['mp_id'] ) if 'mp_id' in md else None,
             'cif_chemformula': q['formula'] or None }
