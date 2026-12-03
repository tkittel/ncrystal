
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


def _impl_create_ncmat_composer( cifloader, *,
                                 skip_dyninfo,
                                 top_comments,
                                 fallback_debye_temp,
                                 quiet,
                                 remap,
                                 no_formula_check ):
    warnings, warnfct = _nc_common._recording_warnfct( quiet )
    composer = _impl_create_ncmat_composer_internal( cifloader = cifloader,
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
    #FIXME: Unlike warningsBlock in NCCIFToNCMAT.cc, there is no limit on the
    #total size. Remove this with the Python route from CIF to NCMAT.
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
    #(as in the normalised compositions from C++, cf. normaliseAtomComposition):
    return {'H2':'D','H3':'T'}.get(name,name)

def _decode_remap( remap ):
    #The element remapping (list of (element, composition) as for
    #NCMATComposer.set_composition) as a dict (element -> composition):
    res = {}
    for elemiso, compos in (remap or []):
        elemiso, compos = _nc_ncmatimpl._decode_composition(elemiso,compos)
        res[ _stdatomname( elemiso ) ] = compos
    return res

def _role_label( idx, nroles ):
    #Composer label of a role, zero-padded so that sorting the labels as text
    #keeps the order of the roles:
    return f'cif_species_{idx:0{len( str( nroles - 1 ) )}}'

def _add_compositions_and_dyninfo( ncmat, roles, *, skip_dyninfo ):
    #Labels _role_label(index) with the compositions of the roles, and their
    #msd values from Uiso (at their uiso temperatures):
    for idx, r in enumerate( roles ):
        lbl = _role_label( idx, len( roles ) )
        ncmat.set_composition( lbl, [ (fr,e) for fr,e in r['composition'] ] )
        if not skip_dyninfo and r['uiso'] is not None:
            assert r['uiso']>0.0
            ncmat.set_dyninfo_msd( lbl, msd=r['uiso'],
                                   temperature=r['uiso_temperature'] )

def _add_sites( ncmat_impl, q, *, warnfct ):
    #The cell and the sites of the crystal query result q (uij must be given
    #for all or none of the sites of a label):
    sites = []
    for idx, r in enumerate( q['roles'] ):
        has_uij = { s['uij'] is not None for s in r['sites'] }
        for s in r['sites']:
            e = ( _role_label( idx, len( q['roles'] ) ), ) + tuple( s['position'] )
            e += ( r['occupancy'], ) if r['occupancy'] != 1.0 else ()
            if has_uij == { True }:
                e += ( tuple( s['uij'] ), )
            sites.append( e )
        if len( has_uij ) > 1:
            lbls = sorted( { lbl for s in r['sites']
                             for lbl in s['source_labels'] } )
            warnfct( 'Anisotropic displacements ignored for CIF sites'
                     f' {", ".join( lbls )}, since they are not available for'
                     ' all sites with the same NCMAT label' )
    st = q['cell']
    ncmat_impl.set_cellsg( a=st['a'], b=st['b'], c=st['c'],
                           alpha=st['alpha'], beta=st['beta'],
                           gamma=st['gamma'], spacegroup=q['setting'] )
    ncmat_impl.set_atomsites( sites )

def _add_description_comments( ncmat, src, *, top_comments, remap_str ):
    #Comments describing the origin of the data:
    if top_comments is not None:
        ncmat.add_comments(top_comments)

    _extracted_description = src.extracted_description
    if not _extracted_description:
        if src.cifsrc.name:
            _extracted_description = [f'CIF data: {src.cifsrc.name}']
        else:
            _extracted_description = ['Anonymous CIF data']
    if _extracted_description:
        ncmat.add_comments(['Crystal structure from:',''])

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

def _check_formula( roles, expected_formula, remap ):
    #Check the formula of the roles against the one of the CIF data (with the
    #remapping, cf. _decode_remap, applied to it):
    def _extract_atomcount( role ):
        occu = role['occupancy']
        npos = sum( s['multiplicity'] for s in role['sites'] )
        return npos * ( int(occu) if occu == int(occu) else float(occu) )
    total_composition = []
    for a in roles:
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

def _impl_create_ncmat_composer_internal( cifloader, *, skip_dyninfo,
                                          top_comments, remap,
                                          no_formula_check, warnfct ):
    from ._cifloadimpl import crystal_query
    src = cifloader
    remap = _decode_remap( remap )
    q = src._crystal
    if remap:
        #(loaded again with the remapping, cf. CIFLoadCfg):
        opts = list( src._composer_query_options )
        for elemiso, compos in sorted( remap.items() ):
            c = ' '.join( f'{float(fr)!r} {n}' for fr, n in compos )
            opts.append( f'remap={elemiso} is {c}' )
        nprev = len( q['warnings'] )
        q = crystal_query( src.cifsrc, src._cifdata,
                           permissive = src._permissive, quiet = True,
                           options = opts )
        #(warnings not already emitted by the CIFLoader):
        for w in q['warnings'][nprev:]:
            warnfct( w )
    remap_prefix = 'With custom remappings: '
    #(cf. resolveUisoTemperature in NCCIFTemperature.cc):
    uiso_prefix = 'When converting CIF to NCMAT, the Uiso (msd) values'
    remap_str = ''
    notices = []
    for n in q['notices']:
        if n.startswith( remap_prefix ):
            remap_str = n[len(remap_prefix):]
        elif not ( skip_dyninfo and n.startswith( uiso_prefix ) ):
            notices.append( n )

    ncmat_impl = _nc_ncmatimpl.NCMATComposerImpl( data = None, fmt = None,
                                                  quiet = False )
    ncmat = _nc_ncmat.NCMATComposer( ncmat_impl )
    _add_compositions_and_dyninfo( ncmat, q['roles'],
                                   skip_dyninfo = skip_dyninfo )
    _add_sites( ncmat_impl, q, warnfct = warnfct )
    _add_description_comments( ncmat, src, top_comments = top_comments,
                               remap_str = remap_str )
    import textwrap
    pref = 'NOTICE: '
    for n in notices:
        #(wrapped as the warnings, cf. _fmt_warnings_for_comments):
        ncmat.add_comments( textwrap.wrap( n, width = 78,
                                           initial_indent = pref,
                                           subsequent_indent = ' '*len(pref),
                                           break_long_words = False,
                                           break_on_hyphens = False ),
                            add_empty_line_divider = True )
    expected_formula = cifloader.raw_cif_chemformula
    if expected_formula and not no_formula_check:
        _check_formula( q['roles'], expected_formula, remap )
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
