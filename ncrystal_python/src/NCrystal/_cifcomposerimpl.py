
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

Internal implementation details for CIFLoader.create_ncmat_composer in
cifutils.py.

"""

__all__ = []

from . import _common as _nc_common
from . import _fmt as _nc_fmt
from . import _ncmatimpl as _nc_ncmatimpl
from . import core as _nc_core
from . import ncmat as _nc_ncmat
from ._cifsrcimpl import _codid2url, _mpid2url
from ._sgsymimpl import _uij_keys


def _impl_create_ncmat_composer( cifloader, *,
                                 uiso_temperature,
                                 skip_dyninfo,
                                 top_comments,
                                 fallback_debye_temp,
                                 quiet,
                                 remap,
                                 no_formula_check ):
    warnings, warnfct = _nc_common._recording_warnfct( quiet )
    composer = _impl_create_ncmat_composer_internal( cifloader = cifloader,
                                                     uiso_temperature = uiso_temperature,
                                                     skip_dyninfo = skip_dyninfo,
                                                     top_comments = top_comments,
                                                     remap = remap,
                                                     no_formula_check = no_formula_check,
                                                     warnfct = warnfct )
    if not skip_dyninfo and fallback_debye_temp and fallback_debye_temp > 0.0:
        composer.allow_fallback_dyninfo( fallback_debye_temp )

    composer.add_comments( _fmt_warnings_for_comments(
        list(cifloader.warnings) + warnings,
        'when loading the CIF data', nwmax = 10 ),
                           add_empty_line_divider = True )
    return composer

def _fmt_warnings_for_comments( warnings, descrtxt, nwmax ):
    #Comment lines listing (message,category) warnings, wrapped:
    import textwrap
    ll=[]
    if not warnings:
        return ll
    ll.append(f'Notice: The following WARNINGS were emitted {descrtxt}:')
    ll.append('')

    wleft=warnings[::-1]
    while wleft:
        w = wleft.pop()
        ncount = 1 + wleft.count(w)
        if ncount > 1:
            wleft = [e for e in wleft if e!=w]
        wmsg,wcat = w
        wmsg = [e.strip() for e in wmsg.splitlines() if e.strip()]
        s0 = f'  {wcat} :' if ncount==1 else f'  ({ncount}x) {wcat} :'
        #Wrapped to 80 columns (incl. the "# " of comments), but with at
        #least 50 for the text, and at most nwmax lines:
        textwidth = max( 50, 80 - 2 - len(s0) - 1 )
        parts = []
        for m in wmsg:
            parts += textwrap.wrap( m, width = textwidth,
                                    break_long_words = False,
                                    break_on_hyphens = False )
        if len(parts) > nwmax:
            hidden = ' '.join( parts[nwmax-1:] )
            parts = parts[:nwmax-1]
            parts.append( f'<{len(hidden)} more characters hidden>' )
        for i, part in enumerate( parts ):
            ll.append( f'{s0 if i==0 else " "*len(s0)} {part}' )
    return ll

def _stdatomname( name ):
    return {'D':'H2','T':'H3'}.get(name,name)

def _apply_remap( src_atoms, remap ):
    #Atoms with the element remapping (list of (element, composition) as for
    #NCMATComposer.set_composition) applied to their compositions. Returns the
    #atoms, the decoded remapping (element -> composition) and a description.
    remap_decoded = {}
    for elemiso, compos in (remap or []):
        elemiso, compos = _nc_ncmatimpl._decode_composition(elemiso,compos)
        elemiso = _stdatomname( elemiso )
        remap_decoded[ elemiso ] = compos
    remap = remap_decoded
    if not remap:
        return src_atoms, remap, ''
    new_src_atoms = []
    for atom in src_atoms:
        if not any( e in remap for fr,e in atom['composition'] ):
            new_src_atoms.append( atom )
            continue
        newcompos = []
        for fr,e in atom['composition']:
            remap_compos = remap.get(e,None)
            if remap_compos is None:
                newcompos.append( (fr,e) )
            else:
                for remap_fr, remap_elem in remap_compos:
                    newcompos.append( ( fr*remap_fr, remap_elem ) )
        d = { k: v for k,v in atom.items() if k!='composition' }
        d['composition'] = newcompos
        new_src_atoms.append( d )
    #For the description:
    remap_strs = []
    for elemiso, compos in sorted(remap.items()):
        compos_str = compos[0][1] if len(compos)==1 else ' '.join( f'{_f:g} {_n}' for _f,_n in compos)
        remap_strs.append(f'{elemiso} -> {compos_str}')
    return tuple( new_src_atoms ), remap, ', '.join(remap_strs)

#Allowed temperatures of Uiso values (kelvin), and the fallback when the CIF
#data specifies none:
_uiso_trange = ( 0.1, 3000.0 )
_uiso_tfallback = 293.0

def _uiso_temperature( cifloader, chosen, *, warnfct ):
    #The temperature (kelvin) associated with the Uiso values: the chosen one,
    #or from the CIF temperature fields, or else the fallback. Returns it with
    #the header comment (string) and whether this comment is a warning.
    #Inconsistent or invalid fields are errors, unless in permissive mode.
    from ._cifreadimpl import cif_temperature_fields as fields
    lo, hi = _uiso_trange
    raw = cifloader._cif_temperatures
    permissive = cifloader._permissive
    present = [ ( f, raw[f] ) for f in fields if raw.get( f ) is not None ]
    head = ( 'When converting CIF to NCMAT, the Uiso (msd) values in the CIF'
             ' data were' )
    if chosen is not None:
        T = float( chosen )
        if not ( lo <= T <= hi ):
            raise _nc_core.NCBadInput( 'Invalid temperature chosen for the Uiso'
                                       f' (msd) values: {T:g}K (must be at'
                                       f' least {lo:g}K and at most {hi:g}K).' )
        s = ( f'{head} explicitly chosen to be associated with a temperature'
              f' of {T:g}K' )
        if len( present ) == 1:
            s += f', overriding the {present[0][0]} CIF field ("{present[0][1]}")'
        elif present:
            vals = [ _cif_temperature( v ) for _, v in present ]
            consistent = ( None not in vals
                           and _consistent_temperatures( *vals ) )
            s += ( ', overriding the ' + ( '' if consistent else 'inconsistent ' )
                   + ' and '.join( f'{f} ("{v}")' for f, v in present )
                   + ' CIF fields' )
        return T, s + '.', False
    notes, is_warning, valid = [], False, []
    for f, v in present:
        x = _cif_temperature( v )
        if x is not None and lo <= x <= hi:
            valid.append( ( f, v, x ) )
            continue
        if not permissive:
            raise _nc_core.NCBadInput( f'The {f} CIF field ("{v}") is not a valid'
                                       ' temperature. Specify the temperature of'
                                       ' the Uiso (msd) values explicitly, or try'
                                       ' permissive mode to ignore it.' )
        warnfct( f'The {f} CIF field ("{v}") is not a valid temperature'
                         ' and is ignored (accepted due to permissive mode).' )
        notes.append( f'The {f} CIF field ("{v}") was not a valid temperature'
                      ' and was ignored, which was only accepted because the'
                      ' conversion was done in permissive mode.' )
        is_warning = True
    if not valid:
        T = _uiso_tfallback
        warnfct( f'The CIF data specifies no {"valid " if notes else ""}'
                         'temperature, so its Uiso (msd) values are assumed to be'
                         f' associated with a fallback temperature of {T:g}K.'
                         ' Specify the temperature explicitly, as this is'
                         ' likely wrong.' )
        s = ( f'{head} assumed to be associated with a fallback temperature of'
              f' {T:g}K, since the CIF data specified no'
              f' {"valid " if notes else ""}temperature. This is likely wrong.' )
        return T, ' '.join( [ s ] + notes ), True
    f0, v0, T = valid[0]
    s = ( f'{head} assumed to be associated with a temperature of {T:g}K,'
          f' based on the {f0} CIF field ("{v0}").' )
    for f, v, x in valid[1:]:
        if _consistent_temperatures( T, x ):
            notes.insert( 0, f'The {f} CIF field ("{v}") was consistent with'
                          ' this (less than 5% different).' )
            continue
        if not permissive:
            raise _nc_core.NCBadInput( f'The {f0} ("{v0}") and {f} ("{v}") CIF'
                                       ' fields are inconsistent, so it is'
                                       ' unclear with which temperature the Uiso'
                                       ' (msd) values are associated. Specify'
                                       ' the temperature explicitly, or try'
                                       f' permissive mode to use the {f0}'
                                       ' value.' )
        warnfct( f'The {f0} ("{v0}") and {f} ("{v}") CIF fields are'
                         ' inconsistent, so the Uiso (msd) values are assumed'
                         f' to be associated with a temperature of {T:g}K,'
                         ' based on the former (accepted due to permissive'
                         ' mode).' )
        notes.insert( 0, f'The {f} CIF field differed ("{v}"), an'
                      ' inconsistency which was only accepted because the'
                      ' conversion was done in permissive mode.' )
        is_warning = True
    return T, ' '.join( [ s ] + notes ), is_warning

def _cif_temperature( value ):
    #Printed CIF number (e.g. "100(2)") as float, or None if not a number:
    from .misc import evaluate_query
    if '@' in value:
        return None#(not a number)
    r = evaluate_query( [ 'cif', 'numbers', 'RAWDATA', value ] )[0]
    return float( r[0] ) if r else None

def _consistent_temperatures( a, b ):
    return abs( a - b ) < 0.05 * max( a, b )

def _add_compositions_and_dyninfo( ncmat, src_atoms, *, skip_dyninfo,
                                   uiso_temperature ):
    #Labels cif_species_<index> with the compositions of the atoms, and their
    #msd values from Uiso (at uiso_temperature):
    for idx, a in enumerate( src_atoms ):
        lbl = f'cif_species_{idx}'
        compos = [ (fr,e) for fr,e in a['composition'] ]
        ncmat.set_composition( lbl, compos )
        if not skip_dyninfo:
            uiso = a.get('uiso',None)
            if uiso is not None:
                assert uiso>0.0
                ncmat.set_dyninfo_msd( lbl, msd=uiso, temperature=uiso_temperature )

def _add_sites( ncmat_impl, src, src_atoms, *, warnfct ):
    #The cell and the sites (uij must be given for all or none of the sites of
    #a label):
    site2atom = src._site2atom
    lbl_has_uij = {}
    for s, iatom in zip( src.sites, site2atom ):
        lbl_has_uij.setdefault( iatom, set() ).add( s['aniso'] is not None )
    sites = []
    for s, iatom in zip( src.sites, site2atom ):
        e = ( f'cif_species_{iatom}', ) + tuple( s['position'] )
        occu = src_atoms[iatom].get('occupancy',1.0)
        e += ( occu, ) if occu != 1.0 else ()
        if s['aniso'] and lbl_has_uij[iatom] == { True }:
            e += ( tuple( s['aniso'][k] for k in _uij_keys ), )
        sites.append( e )
    for iatom, has in sorted( lbl_has_uij.items() ):
        if len( has ) > 1:
            warnfct( 'Anisotropic displacements ignored for CIF sites'
                             f' {", ".join( src_atoms[iatom]["cif_labels"] )},'
                             ' since they are not available for all sites'
                             ' with the same NCMAT label' )

    st = src.cellsg
    ncmat_impl.set_cellsg( a=st['a'], b=st['b'], c=st['c'],
                           alpha=st['alpha'], beta=st['beta'],
                           gamma=st['gamma'], spacegroup=src._sgsetting )
    ncmat_impl.set_atomsites( sites )

def _add_description_comments( ncmat, src, *, top_comments, remap_str ):
    #Comments describing the origin of the data, and a notice:
    if top_comments is not None:
        ncmat.add_comments(top_comments)

    _extracted_description = src.extracted_description
    if not _extracted_description:
        if src.cifsrc.name:
            _ds = 'CIF data' if src.cifsrc.is_remote else 'CIF file'
            _extracted_description = [f'{_ds}: {src.cifsrc.name}']
        else:
            _extracted_description = ['Anonymous CIF data']
    if _extracted_description:
        ncmat.add_comments([('Structure converted (with NCrystal'
                             '.cifutils module) from:'),''])

        _thedescr = list( _extracted_description )#(do not modify the loader)
        if remap_str:
            _codidurl = _codid2url(src.actual_codid) if src.actual_codid else None
            _mpidurl = _mpid2url(src.actual_mpid) if src.actual_mpid else None
            if _codidurl and _codidurl in _thedescr:
                _=f'{_codidurl} [with {remap_str}]'
                _thedescr = [e.replace(_codidurl,_) for e in _thedescr]
            elif _mpidurl and _mpidurl in _thedescr:
                _=f'{_mpidurl} [with {remap_str}]'
                _thedescr = [e.replace(_mpidurl,_) for e in _thedescr]
            else:
                _thedescr+=['',f'Note: With custom remappings: {remap_str}']

        ncmat.add_comments(['  '+e for e in _thedescr])
        ncmat.add_comments([''])

    ncmat.add_comments('IMPORTANT NOTICE: This is a mostly automatic conversion which has not been',add_empty_line_divider=True)
    ncmat.add_comments('                  verified!  In particular the @DYNINFO sections might need')
    ncmat.add_comments('                  post-editing. Before distributing this file to other people,')
    ncmat.add_comments('                  please review this, amend the comments here to document,')
    ncmat.add_comments('                  anything done, and remove this notice.')

def _formula_to_dict( f ):
    #A formula (string, list of (element,count), or dict) as a dict (element ->
    #count), or None if not available or not decodable:
    if not f:
        return None
    if isinstance(f,str):
        return _formula_to_dict( _decode_formula(f) )
    if isinstance(f,dict):
        return f
    res = {}
    for lbl,count in f:
        assert count>=0.0
        if count==0:
            continue
        if lbl in res:
            res[lbl] += count
        else:
            res[lbl] = count
    return res or None

def _decode_formula( s ):
    #A formula string like "Al2 O3" as a dict, or None if not decodable:
    from .atomdata import allElementNames
    _all_elements = allElementNames()
    l1 = [e for e in _all_elements if len(e)==1]+['D','T']
    l2 = [e for e in _all_elements if len(e)==2]
    res = []
    while s.strip():
        s=s.strip()
        c = [ e for e in l2 if s.startswith(e) ]
        if not c:
            c = [ e for e in l1 if s.startswith(e) ]
        if len(c)!=1:
            return None
        c = c[0]
        s=s[len(c):].strip()
        leaddigits = ''
        while s and s[0].isdigit():
            leaddigits += s[0]
            s=s[1:]#nb: no strip here, we want to stop on a space!
        n = int(leaddigits) if leaddigits else 1
        res.append( (c,n) )
    return _formula_to_dict(res)

def _formulas_incompatible( formula1, formula2 ):
    #Whether two formulas (cf. _formula_to_dict) clearly have different
    #proportions (False if either is not available):
    f1 = _formula_to_dict(formula1)
    f2 = _formula_to_dict(formula2)
    if not f1 or not f2:
        return False
    #map D,T,H2,H3 -> H to ensure fewer false positives:
    def _tmp(d):
        return { ('H' if k in ('D','T','H2','H3') else k): v
                 for k,v in d.items() }
    f1,f2 = _tmp(f1),_tmp(f2)
    if f1 == f2:
        return False
    if set(f1.keys()) != set(f2.keys()):
        return True
    kref = next(iter(f1.keys()))
    assert f1[kref] > 0.0 and f2[kref]>0.0
    f2scale = f1[kref]/f2[kref]
    tol = 1e-2#not tighter to avoid false positives!
    for k,v1 in f1.items():
        v2 = f2[k]*f2scale
        if abs(v1-v2)>tol and abs(v1-v2)/(1e-300+abs(v1)+abs(v2)) > tol:
            return True
    return False

def _check_formula( src_atoms, expected_formula, remap ):
    #Check the formula of the atoms against the one of the CIF data (with the
    #remapping applied to it, cf. _apply_remap):
    def _extract_atomcount( atom ):
        occu, npos = atom['occupancy'], len(atom['equivalent_positions'])
        return npos * ( int(occu) if occu == int(occu) else float(occu) )
    total_composition = []
    for a in src_atoms:
        atomcount = _extract_atomcount( a )
        for elemfrac, eleminfo in a['composition']:
            total_composition.append( ( eleminfo, elemfrac * atomcount ) )
    formula = _nc_fmt.format_chemform( total_composition )

    actual_expected_formula_dict = _formula_to_dict( expected_formula )
    if remap and actual_expected_formula_dict:
        newf = {}
        def _collect( _name, _frac ):
            _name = _stdatomname(_name)
            if _name not in newf:
                newf[_name] = _frac
            else:
                newf[_name] += _frac
        for name, frac in actual_expected_formula_dict.items():
            _remapped = remap.get(_stdatomname(name),None)
            if _remapped is not None:
                for remap_frac, remap_name in _remapped:
                    _collect( remap_name, remap_frac * frac )
            else:
                _collect( name, frac )
        actual_expected_formula_dict = newf
    if _formulas_incompatible(total_composition,actual_expected_formula_dict):
        s = f'"{expected_formula}"'
        if remap:
            _ = _nc_fmt.format_chemform( sorted(actual_expected_formula_dict.items() ) )
            s += f' remapped to "{_}"'
        raise _nc_core.NCBadInput(f'Formula encoded in CIF data ({s}) is not compatible with formula of loaded structure ("{formula}")')

def _impl_create_ncmat_composer_internal( cifloader, *, uiso_temperature,
                                          skip_dyninfo, top_comments, remap,
                                          no_formula_check, warnfct ):
    src = cifloader
    src_atoms, remap, remap_str = _apply_remap( src.atoms, remap )
    #DYNINFO analysis can only be done now, where we know the skip_dyninfo and
    #uiso_temperature values:
    ncmat_impl = _nc_ncmatimpl.NCMATComposerImpl( data = None, fmt = None,
                                                  quiet = False )
    ncmat = _nc_ncmat.NCMATComposer( ncmat_impl )
    uiso_comment = None
    if not skip_dyninfo and any( a.get('uiso') is not None for a in src_atoms ):
        uiso_temperature, uiso_comment, is_warning = _uiso_temperature(
            cifloader, uiso_temperature, warnfct = warnfct )
    _add_compositions_and_dyninfo( ncmat, src_atoms, skip_dyninfo = skip_dyninfo,
                                   uiso_temperature = uiso_temperature )
    _add_sites( ncmat_impl, src, src_atoms, warnfct = warnfct )
    _add_description_comments( ncmat, src, top_comments = top_comments,
                               remap_str = remap_str )
    if uiso_comment:
        import textwrap
        pref = 'WARNING: ' if is_warning else 'NOTICE: '
        ncmat.add_comments( textwrap.wrap( uiso_comment, width = 78,
                                           initial_indent = pref,
                                           subsequent_indent = ' '*len(pref) ),
                            add_empty_line_divider = True )
    expected_formula = cifloader.raw_cif_chemformula
    if expected_formula and not no_formula_check:
        _check_formula( src_atoms, expected_formula, remap )
    return ncmat

def _suggest_filename( ncmat_metadata, cifloader ):
    ll = ['autogen']
    ll.append( ncmat_metadata['chemform'] )
    sgnum = ncmat_metadata.get('cellsg',{}).get('spacegroup',None)
    if sgnum:
        ll.append( f'sg{int(sgnum)}' )
    if cifloader.actual_codid:
        ll.append( f'cod{cifloader.actual_codid}' )
    if cifloader.actual_mpid:
        ll.append( f'mp{cifloader.actual_mpid}' )
    return '_'.join(ll) + '.ncmat'
