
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
in cifutils.py and the ncrystal_cif2ncmat command, via the ["cif","load",...]
query and the query handle it returns.

"""

__all__ = []

from . import _sgsymimpl as _nc_sgsymimpl

#Values of the cfg variables cif.refiner etc. (absent for the defaults), in
#the order of the ["cif","load",...] query (cf. NCCIFQuery.cc):
_strvars = ( 'refiner', 'spacegroup', 'tol_symprec', 'tol_uij', 'tol_occu',
             'remap', 'uisotemp', 'atomdata', 'fallbackdt' )

def load_crystal( cifsrc, cifdata, *, options, quiet ):
    #Loads the crystal of the CIF text cifdata from cifsrc (cf.
    #load_crystal_raw).
    dbid = ( f'codid::{int(cifsrc.codid)}' if cifsrc.codid
             else ( f'mpid::{int(cifsrc.mpid)}' if cifsrc.mpid else '' ) )
    return load_crystal_raw( cifsrc.name, dbid, cifdata, options = options,
                             quiet = quiet )

def load_crystal_raw( name, dbid, cifdata, *, options, quiet ):
    #Loads the crystal of the CIF text cifdata, named name (or None) and with
    #the database ID dbid (e.g. "codid::9008460", or empty) with the
    #["cif","load",...] query, with the values of the options dict (cf.
    #load_options, absent for the defaults). Returns (QueryHandle,warnings).
    #FIXME: The C++ loader should check the formula of the CIF data against
    #the loaded crystal (error unless permissive, warning if only matching
    #when ignoring occupancies, with a hint about ASE for data_image<N>), with
    #tests (cf. the cases of tests/scripts/cifformula.py in git history).
    from ._queryhandle import QueryHandle
    from .misc import evaluate_query
    o = options
    assert not ( set( o ) - set( _strvars ) - { 'permissive', 'nomerge' } )
    def b( k ):
        v = o.get( k, False )
        assert isinstance( v, bool )
        return '1' if v else '0'
    def a( k ):
        if k not in o:
            return ''
        assert isinstance( o[k], str )
        return '_' + o[k]
    if not quiet:
        from ._common import infomsg
        infomsg("Parsing CIF data")
    r = evaluate_query( [ 'cif', 'load', '1' if quiet else '0', dbid,
                          b( 'permissive' ), b( 'nomerge' ), 'RAWMODE',
                          *( a( k ) for k in _strvars ), name or '',
                          cifdata ] )
    return QueryHandle( r['handle'] ), r['warnings']

def _valarg( v ):
    #Query argument of a number (or of a string like "20C", unchanged).
    return v if isinstance( v, str ) else repr( float( v ) )

def _remap_arg( remap ):
    #The cif.remap value ("X is ..." items separated by '@') of remap: such a
    #string, or a dict or sequence of items, each a string "X is ..." or a
    #pair (element, composition), with compositions as for
    #NCMATComposer.set_composition (a string, or a list of (fraction,name)).
    items = remap.items() if hasattr( remap, 'items' ) else remap
    if isinstance( items, str ):
        return items
    def fmt_item( e ):
        if isinstance( e, str ):
            return e
        elem, compos = e
        if not isinstance( compos, str ):
            compos = ' '.join( f'{float(fr)!r} {n}' for fr, n in compos )
        return f'{elem} is {compos}'
    return '@'.join( fmt_item( e ) for e in items )

def _atomdata_arg( atomdata ):
    #The cif.atomdata value (lines separated by '@') of atomdata: such a
    #string, or a sequence of lines like "Si 28.09u 4.1491fm 0.004b 0.171b".
    if isinstance( atomdata, str ):
        return atomdata
    return '@'.join( str( e ) for e in atomdata )

def load_options( *, permissive, refiner, nomerge, tol_symprec, tol_uij,
                  tol_occu, spacegroup, remap, uisotemp, fallbackdt,
                  atomdata ):
    #The option values (dict) of load_crystal.
    o = { 'permissive': bool( permissive ), 'nomerge': bool( nomerge ) }
    for k, v in ( ( 'tol_symprec', tol_symprec ), ( 'tol_uij', tol_uij ),
                  ( 'tol_occu', tol_occu ), ( 'uisotemp', uisotemp ),
                  ( 'fallbackdt', fallbackdt ) ):
        if v is not None:
            o[k] = _valarg( v )
    if spacegroup:
        o['spacegroup'] = str( spacegroup )
    if remap:
        o['remap'] = _remap_arg( remap )
    if atomdata:
        o['atomdata'] = _atomdata_arg( atomdata )
    if refiner is not None:
        o['refiner'] = str( refiner )
        if o['refiner'].strip() == 'spglib':
            from ._spglibrefine import register
            register()
    return o

def cifsrc_via_ase( cifsrc, *, quiet ):
    #CIFSource with the CIF data written by ASE of the data of cifsrc (in any
    #format ASE supports).
    from ._ncmatimpl import _cifdata_via_ase
    from .cifutils import CIFSource
    data = cifsrc.filepath or cifsrc.load_data( quiet = quiet )
    cifdata = _cifdata_via_ase( data,
                                ase_format = 'cif' if cifsrc.is_remote else None,
                                quiet = quiet )
    return CIFSource( cifdata )

def loader_fields( q ):
    #The CIFLoader fields (a dict) from the result q of the ["cif","crystal",
    #ID] query.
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

def composer_state( d ):
    #NOTE: The NCMATComposerImpl state (cf. _ncmatimpl.py) from the result d
    #of the ["cif","composerstate",ID] query (cf. streamComposerState in
    #NCCIFQuery.cc), with tuples where JSON has lists.
    d = dict( d )
    d['compositions'] = { k: [ tuple( e ) for e in v ]
                          for k, v in d['compositions'].items() }
    ap = dict( d['atompos'] )
    ap['sites'] = [ tuple( e ) for e in ap['sites'] ]
    if 'uij' in ap:
        ap['uij'] = [ ( tuple( u ) if u is not None else None )
                      for u in ap['uij'] ]
    d['atompos'] = ap
    return d
