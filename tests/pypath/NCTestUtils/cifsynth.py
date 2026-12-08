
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


# Tests of CIF loading with the synthetic CIF files in tests/data/cifsynth.
#
# The synthesised files replicate issues seen in real CIF files (COD, Materials
# Project, McStas data dir, ...), covering all space group settings, symmetry
# information, number formats, site and displacement data, warnings and errors.
# Files are written for code coverage, and are unsuitable for physics usage.
#
# Each file is loaded (in permissive mode if the default mode fails), and a
# summary is printed. For some files, the material is also created. The long
# tests also print the NCMAT data (snipped), and check that the NCMATComposer
# gives the same NCMAT data (cf. NCTestUtils/cifncmat.py).

import pathlib

import NCrystalDev as NC
import NCrystalDev.cifutils as nc_cifutils

from .dirs import get_named_test_data_dir

#The files of the normal test (selected to cover all errors, warnings, symmetry
#information and number formats of the full set, but not all space group
#settings). The full set is tested in the long tests:
_short_numbers = """
    0005 0006 0007 0009 0010 0013 0016 0017 0018 0019 0022 0023 0024 0025
    0032 0035 0039 0046 0049 0052 0053 0054 0059 0066 0068 0069 0070 0074
    0078 0079 0082 0095 0103 0108 0110 0117 0122 0131 0132 0133 0139 0179
    0237 0246 0248 0253 0255 0259 0263 0266 0267 0271 0287 0291 0294 0295
    0301 0302 0304 0314 0329 0343 0357 0358 0361 0383 0385 0394 0395 0416
    0424 0442 0450 0481 0495 0500 0509 0519 0520 0521 0522 0524 0525 0526
    0527 0529 0531 0533 0535 0537 0539 0540 0541 0542 0543 0544 0545
    0546
"""
short_test_files = tuple( f'cs{n}.cif' for n in _short_numbers.split() )

#The long tests each cover a fixed range of file numbers (so a new file only
#affects the last test):
long_block_size = 30
long_nparts = 19
#Slow files (large structures), tested separately by run_long_large:
long_large_files = ( 'cs0498.cif', 'cs0507.cif' )

def all_files():
    d = pathlib.Path( get_named_test_data_dir( 'cifsynth' ) )
    return sorted( d.glob( 'cs*.cif' ), key = lambda p : p.name )

def _errmsg( e ):
    msg = f'{e.__class__.__name__}: {e}'
    #Messages printed without details which depend on versions. Remove this
    #when requiring spglib>=2.7 (older versions give no reason):
    for p in ( 'spglib could not analyse the crystal structure', ):
        if p in msg:
            msg = msg[:msg.index(p)+len(p)]
    return msg

def _load( f, permissive ):
    try:
        lc = nc_cifutils.CIFLoader( f, quiet = True, permissive = permissive )
    except NC.NCException as e:
        return None, _errmsg( e ), []
    return lc, None, [ msg for msg, _ in lc.warnings ]

def _header_warnings( txt ):
    #Distinct warning texts listed in the NCMAT comments (unwrapped, with a
    #truncation note removed), and the number of hidden ones:
    import re
    res, cur, inblock, nhidden = [], None, False, 0
    for line in txt.splitlines():
        if line.startswith( '# Notice: The following WARNINGS were emitted' ):
            inblock = True
            continue
        if not inblock:
            continue
        m = re.match( r'^#   (?:\([0-9]+x\) )?\S+ : (.*)$', line )
        if m:
            cur = [ m.group(1) ]
            res.append( cur )
        elif cur is not None and line.startswith( '#     ' ):
            cur.append( line[1:].strip() )
        elif re.match( r'^#   <[0-9]+ more warnings? hidden>$', line ):
            nhidden = int( line.split( '<' )[1].split()[0] )
            break
        elif line.strip() != '#' or cur is not None:
            break
    out = set()
    for parts in res:
        s = ' '.join( parts )
        out.add( re.sub( r' ?<[0-9]+ more characters hidden>$', '', s ) )
    return out, nhidden

def _check_header_warnings( f, permissive ):
    #The NCrystal warnings shown when converting (not quiet) must be those in
    #the NCMAT header (which lists repeats with their count, while they are
    #shown once), and the NCMAT data must not depend on quiet:
    from NCrystalDev.msg import MsgCtrl
    with MsgCtrl( spy = ['warning'], block = ['info','warning','raw'] ) as mc:
        lc = nc_cifutils.CIFLoader( f, permissive = permissive )
        try:
            composer = lc.create_ncmat_composer()
        except NC.NCException:
            return#(errors are reported elsewhere)
    shown = [ m for m, c in mc.warnings if c == 'NCrystalWarning' ]
    with MsgCtrl( block = ['info','warning','raw'] ):
        try:
            txt = composer.create_ncmat()
        except NC.NCException:
            return#(errors are reported elsewhere)
        lc_quiet = nc_cifutils.CIFLoader( f, permissive = permissive,
                                          quiet = True )
        txt_quiet = lc_quiet.create_ncmat_composer().create_ncmat()
    inheader, nhidden = _header_warnings( txt )
    def matches( m ):
        m = ' '.join( m.split() )
        return any( m == h or ( h and m.startswith( h ) ) for h in inheader )
    #(the last ones can be hidden due to the size limit, nhidden counting
    #repeats):
    nlisted = len( inheader )
    if ( len( set( shown ) ) != len( shown )
         or not ( nlisted + min( nhidden, 1 ) <= len( shown )
                  <= nlisted + nhidden )
         or not all( matches( m ) for m in shown[:nlisted] )
         or txt != txt_quiet ):
        raise SystemExit( f'NCMAT header warnings of {f.name} do not match'
                          ' those shown, or depend on quiet' )

def _summary( lc ):
    sg = lc.cellsg.get( 'spacegroup', {} )
    naniso = sum( 1 for s in lc.sites if s.get( 'aniso' ) )
    q = lc._crystal()
    return ( f'SG-{sg.get("number")} ({q["setting"]}),'
             f' {len(lc.sites)} sites, {len(q["roles"])} atoms,'
             f' {naniso} with uij' )

def _md5( lines ):
    import hashlib
    return hashlib.md5( '\n'.join( lines ).encode() ).hexdigest()[:12]

def _snip_lines( lines, nmax = 15, nkeep = 5 ):
    #All lines if at most nmax, else the first and last nkeep around a line
    #with the number and checksum of the others:
    if len( lines ) <= nmax:
        return list( lines )
    mid = lines[nkeep:-nkeep]
    return ( lines[:nkeep]
             + [ f'<<<SNIPPED {len(mid)} LINES, MD5={_md5( mid )}>>>' ]
             + lines[-nkeep:] )

def _snip_header( lines ):
    #The header lines, with the warnings block (which the logs show unwrapped
    #already) replaced by a line with its number of lines and checksum:
    i0 = next( ( i for i, ln in enumerate( lines ) if ln.startswith(
        '# Notice: The following WARNINGS were emitted' ) ), None )
    if i0 is None:
        return list( lines )
    i1 = i0 + 1
    while i1 < len( lines ) and ( lines[i1] == '#'
                                  or lines[i1].startswith( '#   ' ) ):
        i1 += 1
    while i1 > i0 + 1 and lines[i1-1] == '#':
        i1 -= 1
    b = lines[i0:i1]
    return ( lines[:i0]
             + [ ( f'# <<<SNIPPED WARNINGS BLOCK OF {len(b)} LINES,'
                   f' MD5={_md5( b )}>>>' ) ]
             + lines[i1:] )

def snipped_ncmat( txt ):
    """NCMAT data shortened for logs: The header in full, except for the
    warnings block. Sections in full up to 15 lines, else the first and last 5
    lines. @DYNINFO sections in full up to 5, else the first, the two middle
    and the last. Snipped parts are replaced by lines with their checksum."""
    lines = txt.splitlines()
    i = next( ( i for i, ln in enumerate( lines ) if ln.startswith( '@' ) ),
              len( lines ) )
    res = _snip_header( lines[:i] )
    secs = []
    for ln in lines[i:]:
        if ln.startswith( '@' ):
            secs.append( [ ln ] )
        else:
            secs[-1].append( ln )
    def show( sec ):
        res.append( sec[0] )
        res.extend( _snip_lines( sec[1:] ) )
    def snip( blocks ):
        if blocks:
            flat = [ ln for b in blocks for ln in b ]
            res.append( f'<<<SNIPPED {len(blocks)} @DYNINFO BLOCKS,'
                        f' MD5={_md5( flat )}>>>' )
    i = 0
    while i < len( secs ):
        if secs[i][0] != '@DYNINFO':
            show( secs[i] )
            i += 1
            continue
        j = i
        while j < len( secs ) and secs[j][0] == '@DYNINFO':
            j += 1
        dyn, i = secs[i:j], j
        if len( dyn ) <= 5:
            for d in dyn:
                show( d )
            continue
        n = len( dyn )
        m1, m2 = ( n - 1 ) // 2, n // 2 + ( 1 if n % 2 else 0 )
        show( dyn[0] )
        snip( dyn[1:m1] )
        show( dyn[m1] )
        show( dyn[m2] )
        snip( dyn[m2+1:-1] )
        show( dyn[-1] )
    return '\n'.join( res )

def _material( lc ):
    try:
        txt = lc.create_ncmat()
        NC.registerInMemoryFileData( 'cifsynth.ncmat', txt )
        cfg = 'cifsynth.ncmat;dcutoff=0.5'
        info = NC.createInfo( cfg )
        NC.createScatter( cfg + ';comp=bragg' )
    except NC.NCException as e:
        return f'material: {_errmsg( e )}'
    hkl = list( info.hklObjects() )
    dmax = max( h.d for h in hkl ) if hkl else None
    return ( f'material: {len(hkl)} hkl families'
             + ( f', dmax={dmax:.5g}' if dmax else '' ) )

def _ncmat( f, lc ):
    #The NCMAT data of lc (snipped), and the variants of the options for which
    #the NCMATComposer gives the same NCMAT data:
    from .cifncmat import compare, variants
    try:
        txt = lc.create_ncmat()
    except NC.NCException as e:
        print( f'  ncmat error: {_errmsg( e )}' )
    else:
        print( '  ncmat:' )
        for ln in snipped_ncmat( txt ).splitlines():
            print( f'    {ln}' if ln else '' )
    res = [ descr for descr, kw in variants if compare( f, **kw ) ]
    print( '  identical texts of composer: ' + ( ', '.join( res ) or 'none' ) )

def check_file( f, with_material, with_ncmat = False ):
    #spglib<2.5 (e.g. 2.3.1 in Ubuntu 24.04) prints warnings from C code to
    #stderr, which are filtered out here (remove when requiring spglib>=2.5):
    import os
    import sys

    import spglib
    old_spglib = tuple( int(e) for e in spglib.__version__.split('.')[:2] ) < (2,5)
    if not old_spglib or os.name != 'posix':
        return _check_file( f, with_material, with_ncmat )
    import contextlib
    import ctypes
    import tempfile
    libc = ctypes.CDLL( None )
    streams = ( ( 1, sys.stdout ), ( 2, sys.stderr ) )
    def flush():
        for _, s in streams:
            s.flush()
        libc.fflush( None )
    flush()
    with contextlib.ExitStack() as stack:
        saved = [ ( fd, os.dup( fd ), s,
                    stack.enter_context( tempfile.TemporaryFile() ) )
                  for fd, s in streams ]
        for fd, _, _, tmp in saved:
            os.dup2( tmp.fileno(), fd )
        try:
            _check_file( f, with_material, with_ncmat )
        finally:
            flush()
            for fd, orig, s, tmp in saved:
                os.dup2( orig, fd )
                os.close( orig )
                tmp.seek( 0 )
                for line in tmp.read().decode().splitlines( keepends = True ):
                    if not line.startswith( 'spglib:' ):
                        s.write( line )
            flush()

def _check_file( f, with_material, with_ncmat ):
    print( f'{f.name}:' )
    lc = None
    for permissive in ( False, True ):
        lc, err, wl = _load( f, permissive )
        mode = 'permissive' if permissive else 'default'
        for w in wl:
            print( f'  {mode} warning: {w}' )
        if lc is None:
            print( f'  {mode} error: {err}' )
            continue
        print( f'  {mode}: {_summary( lc )}' )
        _check_header_warnings( f, permissive )
        break
    if lc is not None and with_material:
        print( f'  {_material( lc )}' )
    if lc is not None and with_ncmat:
        _ncmat( f, lc )

def run( files, with_ncmat = False ):
    """Test the files. Every fourth file also creates the material (if loading
    succeeds)."""
    for f in files:
        check_file( f, with_material = ( int( f.stem[2:] ) % 4 == 0 ),
                    with_ncmat = with_ncmat )

def run_short():
    run( [ f for f in all_files() if f.name in short_test_files ] )

def _long_files():
    nmax = long_nparts * long_block_size
    files = all_files()
    bad = [ f.name for f in files if not 1 <= int( f.stem[2:] ) <= nmax ]
    if bad:
        raise SystemExit( f'Files not in any long test (add more): {bad}' )
    missing = set( long_large_files ) - { f.name for f in files }
    if missing:
        raise SystemExit( f'Missing files: {sorted(missing)}' )
    return files

def run_long( part ):
    """Test the files with numbers in the range of the given part (1 to
    long_nparts), with NCMAT data, except long_large_files."""
    assert 1 <= part <= long_nparts
    lo, hi = ( part - 1 ) * long_block_size + 1, part * long_block_size
    run( [ f for f in _long_files() if lo <= int( f.stem[2:] ) <= hi
           and f.name not in long_large_files ], with_ncmat = True )

def run_long_large():
    """Test the long_large_files, with NCMAT data."""
    run( [ f for f in _long_files() if f.name in long_large_files ],
         with_ncmat = True )
