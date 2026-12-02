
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


def crystal_query( cifsrc, cifdata, *, permissive, options ):
    #The ["cif","crystal",...] query (cf. NCCIFQuery.cc) of the CIF text
    #cifdata from cifsrc, with the OPTION arguments in options.
    from .misc import evaluate_query
    if cifsrc.codid:
        options = options + [ f'database_id=codid::{int(cifsrc.codid)}' ]
    elif cifsrc.mpid:
        options = options + [ f'database_id=mpid::{int(cifsrc.mpid)}' ]
    return evaluate_query( [ 'cif', 'crystal',
                             'permissive' if permissive else 'strict',
                             *( x for o in options for x in ( 'RAWDATA', o ) ),
                             'RAWDATA', cifsrc.name or '',
                             'RAWDATA', cifdata ] )

def load_options( *, refine_with_spglib, merge_equiv, tols, permissive,
                  quiet, override_spacegroup ):
    #The OPTION arguments of crystal_query for CIFLoader.__init__.
    o = [ f'tol_symprec={tols["symprec"]!r}', f'tol_uij={tols["uij"]!r}',
          f'tol_occu={tols["occu"]!r}', f'allow_merge={int(merge_equiv)}' ]
    if override_spacegroup:
        o.append( f'override_spacegroup={override_spacegroup}' )
    if refine_with_spglib:
        from ._spglibrefine import register
        register()
        o.append( 'refiner=spglib:'
                  f'tol_symprec={tols["symprec"]!r};tol_uij={tols["uij"]!r};'
                  f'tol_occu={tols["occu"]!r};permissive={int(permissive)};'
                  f'quiet={int(quiet)}' )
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
