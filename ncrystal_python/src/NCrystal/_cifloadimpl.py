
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
in cifutils.py.

"""

__all__ = []

from . import core as _nc_core
from ._cifreadimpl import _extract_descr, read_cif
from ._cifsitesimpl import (
    _impl_find_sites,
    _impl_group_sites,
    check_split_sites,
    collect_atoms,
    merge_atoms,
)


def _snapped_cell( setting, cell ):
    #Returns the sgsym cell query result ({'cell':..,'error_msg':..}) for the
    #cell (dict of printed values) in the setting, with lenient tolerances.
    from .misc import evaluate_query
    return evaluate_query( [ 'sgsym', 'cell', 'lenient', '0', setting,
                             'RAWDATA',
                             ','.join( cell[k] for k in ( 'a', 'b', 'c',
                                                          'alpha', 'beta',
                                                          'gamma' ) ) ] )

def _expected_atom_count( cif_content ):
    #Total number of atoms in the cell, if stated in the CIF data:
    from .misc import evaluate_query
    v = cif_content.atom_type_number_in_cell
    if not v or any( e is None for e in v ):
        return None
    txt = '@'.join( v )
    if txt.count( '@' ) != len( v ) - 1:
        return None#(values which are not numbers)
    n = evaluate_query( [ 'cif', 'numbers', 'RAWDATA', txt ] )
    if any( e is None for e in n ):
        return None#(values which are not numbers)
    return sum( e[0] for e in n )

def load_cif_data( cifsrc, cifdata, *, quiet, refine_with_spglib,
                   merge_equiv, tols, permissive, warnfct,
                   override_spacegroup = None ):
    #Returns the CIFLoader fields (a dict) for the CIF text cifdata, from the
    #CIFSource cifsrc. Warnings are passed to warnfct.
    from types import MappingProxyType

    from .misc import evaluate_query
    dict_ro, list_ro = MappingProxyType, tuple

    result = {}
    result['cifsrc'] = cifsrc
    result['cifdata'] = cifdata

    cif_content = read_cif( cifdata, name = cifsrc.name,
                            permissive = permissive, quiet = quiet,
                            warnfct = warnfct,
                            override_spacegroup = override_spacegroup )
    result['cif_temperatures'] = cif_content.temperatures

    setting = cif_content.setting
    cell = cif_content.cell
    expect_sgno = None
    snapped = _snapped_cell( setting, cell )
    if snapped['cell'] is not None:
        cellsg = dict( snapped['cell'] )
    else:
        #The cell does not quite have the symmetry of the space group. This is
        #only accepted if refining the structure finds the same space group:
        if not refine_with_spglib:
            raise _nc_core.NCBadInput( 'Unit cell not compatible with the'
                                       ' space group of the CIF data:'
                                       f' {snapped["error_msg"]}' )
        expect_sgno = int( setting.split(':')[0] )
        keys = ( 'a', 'b', 'c', 'alpha', 'beta', 'gamma' )
        txt = '@'.join( str( cell[k] ) for k in keys )
        if txt.count( '@' ) != len( keys ) - 1:
            raise _nc_core.NCBadInput( 'Invalid character "@" in the cell'
                                       ' parameters of the CIF data' )
        vals = evaluate_query( [ 'cif', 'numbers', 'RAWDATA', txt ] )
        cellsg = { k: v[0] for k, v in zip( keys, vals ) }
    info = evaluate_query( [ 'sgsym', 'info', 'strict', setting ] )
    cellsg['spacegroup'] = dict_ro( { 'number': int( setting.split(':')[0] ),
                                      'hm': info['hm'] } )

    collected_atoms = collect_atoms( cif_content, setting, cell, tols = tols,
                                     permissive = permissive,
                                     warnfct = warnfct )
    final_atoms = merge_atoms( collected_atoms, _expected_atom_count( cif_content ),
                               setting, cell )
    check_split_sites( final_atoms, permissive = permissive,
                       warnfct = warnfct )

    if not refine_with_spglib:
        warnfct('Structure refinement and verification with spglib was disabled due to explicit request.')

    cellsg, sites, setting = _impl_find_sites( cellsg, final_atoms, setting,
                                               tols = tols,
                                               refine = refine_with_spglib,
                                               permissive = permissive,
                                               quiet = quiet,
                                               warnfct = warnfct )
    if expect_sgno is not None:
        sgno = int( cellsg['spacegroup']['number'] )
        if sgno != expect_sgno:
            raise _nc_core.NCBadInput(
                'The unit cell parameters are not compatible with the space'
                f' group of the CIF data ({expect_sgno}), and refining the'
                f' structure gives space group {sgno}. If the declared'
                ' symmetry is trusted, try again with a larger tolerance'
                ' (tol).' )
        warnfct( 'The unit cell parameters do not exactly fit the'
                         f' space group of the CIF data ({expect_sgno}), so'
                         ' the structure was refined to exactly consistent'
                         ' cell parameters' )

    if int(cellsg['spacegroup']['number']) == 1:
        warnfct( 'The structure has no symmetry beyond space group 1'
                         ' (P1). This is rare for real crystals and might'
                         ' indicate a supercell or low-precision coordinates.'
                         ' Be wary!' if refine_with_spglib else
                         'The structure has space group 1 (P1), and was not'
                         ' checked for further symmetry. Be wary!' )

    atoms, site2atom = _impl_group_sites( sites, tols = tols,
                                          merge_equiv = merge_equiv )
    result['cellsg'] = dict_ro( cellsg )
    result['atoms'] = list_ro( dict_ro(a) for a in atoms )
    result['sites'] = list_ro( dict_ro(e) for e in sites )
    result['site2atom'] = tuple( site2atom )
    result['sgsetting'] = setting

    ( result['cifdescr'], result['actual_codid'], result['actual_mpid'],
      result['cif_chemformula'] ) = _extract_descr( cif_content.provenance,
                                                  cif_content.formula, cifsrc,
                                                  warnfct = warnfct )
    return result
