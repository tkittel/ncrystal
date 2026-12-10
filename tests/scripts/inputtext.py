#!/usr/bin/env python3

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

# Tests of input texts: bytes items of queries, passed via placeholders (see
# ncrystal_jsonquery_inputtext) to queries accepting them.

import NCTestUtils.enable_fpe # noqa F401
import NCrystalDev as NC
from NCrystalDev.misc import evaluate_query as q
from NCrystalDev._chooks import _get_raw_cfcts

def show( title, fct, *args ):
    try:
        res = fct( *args )
    except NC.NCException as e:
        res = f'{e.__class__.__name__}: {e}'
    print( f'{title}: {res!r}' )

texts = [ b'plain', b'with\x07bell', b'-leading dash', b'nul\x00inside',
          'utf8 \u00e5'.encode(), b'' ]
#(text output stops at NUL chars, as JSON results are C strings):
res = q( [ 'test', 'inputtext', *texts ] )
print( 'round trip lengths:', [ n for n, _ in res ] == [ len(t) for t in texts ] )
print( 'round trip texts:', [ t for _, t in res ] )
print( 'mixed with plain items:',
       q( [ 'test', 'inputtext', 'a', b'b', 'c' ] ) )
big = b'x' * 10_000_000
print( 'large text length:', q( [ 'test', 'inputtext', big ] )[0][0] )

#Placeholders are used once, and discarded after the query using them:
rawfct = _get_raw_cfcts()
p = rawfct['jsonquery_inputtexts']( [ b'once' ] )[0]
print( 'placeholder:', p.split('::')[0] )
show( 'first use', q, [ 'test', 'inputtext', p ] )
show( 'second use', q, [ 'test', 'inputtext', p ] )
p = rawfct['jsonquery_inputtexts']( [ b'unused' ] )[0]
show( 'in a failing query', q, [ 'version', p ] )
show( 'used after that', q, [ 'test', 'inputtext', p ] )
show( 'unknown placeholder', q,
      [ 'test', 'inputtext', '__ncrystal__txtinput::999999::3' ] )
show( 'size mismatch', lambda : q( [ 'test', 'inputtext',
      rawfct['jsonquery_inputtexts']( [ b'abc' ] )[0][:-1] + '7' ] ) )

#MatCfg handles from text data given as input text:
data = NC.createTextData( 'Al_sg225.ncmat' ).rawData
for d in ( data, data.encode() ):
    m = q( [ 'createhandle', 'matcfg', 'RAWDATA', 'temp=200K', 'RAWDATA', d,
             'ncmat' ] )
    i = q( [ 'createhandle', 'info', m ] )
    print( f'matcfg from {type(d).__name__} text data, structure:',
           q( [ 'infohandle', i, 'structure' ] )['a'] )
    q( [ 'handle', 'release', i ] )
    q( [ 'handle', 'release', m ] )
