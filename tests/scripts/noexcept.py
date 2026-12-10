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

# Tests of ["noexcept",...], which runs a query and reports errors in the
# result instead of raising them.

import NCTestUtils.enable_fpe # noqa F401
import NCrystalDev as NC
from NCrystalDev.misc import evaluate_query as q

def show( title, query ):
    try:
        res = q( query )
    except NC.NCException as e:
        res = f'raised {e.__class__.__name__}: {e}'
    print( f'{title}: {res}' )

show( 'success', [ 'noexcept', 'version' ] )
show( 'same as without noexcept',
      [ 'noexcept', 'atomdb', 'atomdata', 'Al' ] )
print( '   :', q( [ 'noexcept', 'atomdb', 'atomdata', 'Al' ] )['result']
       == q( [ 'atomdb', 'atomdata', 'Al' ] ) )
show( 'BadInput', [ 'noexcept', 'infohandle', '999', 'basic' ] )
show( 'FileNotFound', [ 'noexcept', 'createhandle', 'matcfg', 'RAWDATA',
                        'nonexisting.ncmat' ] )
show( 'unknown key', [ 'noexcept', 'foo' ] )
m = q( [ 'createhandle', 'matcfg', 'RAWDATA',
         'phases<0.5*Al_sg225.ncmat&0.5*Cu_sg225.ncmat>' ] )
i = q( [ 'createhandle', 'info', m ] )
show( 'LogicError', [ 'noexcept', 'infohandle', i, 'structure' ] )
q( [ 'handle', 'release', m ] )
q( [ 'handle', 'release', i ] )
show( 'nested', [ 'noexcept', 'noexcept', 'version' ] )
show( 'empty', [ 'noexcept' ] )
show( 'invalid query', [ 'noexcept', 'version', '-x' ] )
show( 'invalid query in noexcept item', [ 'noexcept', '-x' ] )

#Warnings emitted while running the query:
for opt in ( [], [ 'warnings_spy' ], [ 'warnings_collect' ],
             [ 'warnings_quiet' ] ):
    print( f'warnings {opt}:' )
    show( '   result', [ 'noexcept', *opt, 'test', 'warning', 'w1', 'w2' ] )
    show( '   error', [ 'noexcept', *opt, 'version', 'foo' ] )
show( 'only option', [ 'noexcept', 'warnings_spy' ] )
show( 'option twice', [ 'noexcept', 'warnings_spy', 'warnings_spy', 'version' ] )
print( 'warning after noexcept is printed again:' )
q( [ 'test', 'warning', 'w3' ] )
