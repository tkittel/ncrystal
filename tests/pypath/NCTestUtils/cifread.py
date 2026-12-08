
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


# Reading of CIF data for tests: the reading stage (before grouping and
# refinement) via the ["test","cifstructure",...] query, with the description
# of the same data from the ["cif","load",...] and ["cif","crystal",ID]
# queries.

from NCrystalDev._queryhandle import QueryHandle
from NCrystalDev._sgsymimpl import _uij_keys
from NCrystalDev.misc import evaluate_query


def _atom( a ):
    #Atom of the query (cf. getAtoms in NCCIFSites.hh) as dict, with the tensor
    #as dict (keys u11,...,u23):
    return { 'cif_labels': tuple( a['labels'] ),
             'composition': tuple( tuple( c ) for c in a['composition'] ),
             'occupancy': a['occupancy'],
             'uiso': a['uiso'],
             'aniso': dict( zip( _uij_keys, a['uij'] ) ) if a['uij'] else None,
             'positions': [ tuple( p ) for p in a['positions'] ] }

class CIFContent:
    #Content of CIF data: the cell as printed (missing angles are "90"), the
    #space group setting (e.g. "227:2"), the atoms (cf. _atom) and the
    #description (dict with 'lines', 'codid', 'mpid' and 'formula').
    __slots__ = ( 'atoms', 'cell', 'description', 'setting' )
    def __init__( self, *, cell, setting, atoms, description ):
        self.cell = cell
        self.setting = setting
        self.atoms = atoms
        self.description = description

def read_cif( cifdata, *, name, permissive, warnfct,
              spacegroup = None ):
    #Returns the CIFContent of the CIF text cifdata (with the name for
    #messages), in permissive mode or not, with the space group setting
    #overridden if requested. Warnings of the reading stage are passed to
    #warnfct.
    sg = spacegroup or ''
    q = evaluate_query( [ 'test', 'cifstructure', '0',
                          '1' if permissive else '0', 'RAWMODE',
                          '_' + sg if sg else '', '', '', name or '',
                          cifdata ] )
    for w in q['warnings']:
        warnfct( w )
    st = q['structure']
    cell = {}
    for k in ( 'a', 'b', 'c', 'alpha', 'beta', 'gamma' ):
        isangle = k in ( 'alpha', 'beta', 'gamma' )
        v = st[ ( '_cell_angle_' if isangle else '_cell_length_' ) + k ]
        cell[k] = None if v is None else v[0]
    r = evaluate_query( [ 'cif', 'load', '0', '', '1' if permissive else '0',
                          '0', 'RAWMODE', '', '', '_' + sg if sg else '',
                          *( [ '' ] * 7 ), name or '', cifdata ] )
    with QueryHandle( r['handle'] ) as h:
        d = evaluate_query( [ 'cif', 'crystal', h.hid() ] )
    md = dict( d['metadata'] )
    def dbid( key ):
        return int( md[key] ) if key in md else None
    return CIFContent(
        cell = cell,
        setting = q['spacegroup_setting'],
        atoms = [ _atom( a ) for a in q['atoms'] ],
        description = { 'lines': d['description'],
                        'codid': dbid( 'cod_id' ),
                        'mpid': dbid( 'mp_id' ),
                        'formula': d['formula'] } )
