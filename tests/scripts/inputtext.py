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

# Tests of texts given as bytes query items (with any bytes).

import NCTestUtils.enable_fpe # noqa F401
import NCrystalDev as NC
from NCrystalDev.misc import evaluate_query as q

texts = [ b'plain', b'with\x07bell', b'-leading dash', b'#<>&;',
          b'nul\x00inside', 'utf8 \u00e5'.encode(), b'' ]
#(text output stops at NUL chars, as streamJSON stops there):
res = q( [ 'test', 'inputtext', *texts ] )
print( 'round trip lengths:', [ n for n, _ in res ] == [ len(t) for t in texts ] )
print( 'round trip texts:', [ t for _, t in res ] )
print( 'mixed with plain items:',
       q( [ 'test', 'inputtext', 'a', b'b', 'c' ] ) )
big = b'x' * 10_000_000
print( 'large text length:', q( [ 'test', 'inputtext', big ] )[0][0] )

#MatCfg handles from text data given as str or bytes:
data = NC.createTextData( 'Al_sg225.ncmat' ).rawData
for d in ( data, data.encode() ):
    m = q( [ 'createhandle', 'matcfg', 'temp=200K', d,
             'ncmat' ] )
    i = q( [ 'createhandle', 'info', m ] )
    print( f'matcfg from {type(d).__name__} text data, structure:',
           q( [ 'infohandle', i, 'structure' ] )['a'] )
    q( [ 'handle', 'release', i ] )
    q( [ 'handle', 'release', m ] )
