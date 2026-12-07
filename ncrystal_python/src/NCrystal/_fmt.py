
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

"""Internal utilities for formatting values."""

def fmt( value ):
    #Like our C++ NC::fmt() (i.e. NC::dbl2shortstr): shortest round-trip
    #digits, in plain form only for decimal exponents -5<E<7 and when the
    #exponent form is not at least 2 characters shorter.
    s = repr( float( value ) or 0.0 )
    if s[-1] not in '0123456789':
        return s#inf, nan
    sign, s = ( '-', s[1:] ) if s[0] == '-' else ( '', s )
    m, _, e = s.partition( 'e' )
    ip, _, fp = m.partition( '.' )
    d = ip + fp
    nlead = len( d ) - len( d.lstrip( '0' ) )
    d = d.strip( '0' )
    if not d:
        return '0'
    k, E = len( d ), int( e or 0 ) + len( ip ) - 1 - nlead
    s_exp = f'{sign}{d[0]}{"." if k > 1 else ""}{d[1:]}e{E}'
    if not ( -5 < E < 7 ):
        return s_exp
    if E < 0:
        s_plain = f'{sign}0.{"0"*(-E-1)}{d}'
    else:
        fpart = d[E+1:]
        s_plain = ( f'{sign}{d[:E+1]}{"0"*(E+1-k)}'
                    f'{"." if fpart else ""}{fpart}' )
    return s_exp if len( s_exp ) + 2 <= len( s_plain ) else s_plain

def _hexdoubles( values ):
    #The values (flattened) as a text with 16 hex digits for each, the 8
    #bytes of the IEEE 754 double in little-endian order, for passing many
    #numbers to C++ queries exactly and much faster than as decimal texts:
    if hasattr( values, 'ravel' ):
        from ._numpy import _np
        a = _np.ascontiguousarray( values, dtype = '<f8' )
        return a.ravel().tobytes().hex()
    import struct
    v = _flat_values( values )
    return struct.pack( f'<{len(v)}d', *v ).hex()

def _strquery( query ):
    #Query returning a JSON string without escapes, so no need for a JSON
    #decoder (e.g. texts separated by spaces):
    from ._miscimpl import evalquery
    raw = evalquery( query, unpack = False, readonly = False,
                     huge_arrays = False )
    assert raw[0] == '"' and raw[-1] == '"' and '\\' not in raw
    return raw[1:-1]

def _parse_text( t ):
    if '/' in t:
        p, q = t.split( '/' )
        return float( p ) / float( q )
    return float( t )

def fmt_vector_rtol( values, rtol, *, is_grid = False,
                     strip_leading_zero = True, max_denominator = 0 ):
    #Texts for values, rounded to the significant digits for the relative
    #tolerance rtol (the fewest n with 10^(1-n) <= rtol, or exact if more than
    #15 would be needed), so they read back within rtol/2 of the values, and
    #formatting the read back values gives the same texts. Zeros are written
    #as "0". With max_denominator, values in (0,1) which are fractions p/q
    #with q up to that within the precision are written as such (then within
    #rtol). For a grid, more digits are used where needed so neighbouring
    #values also keep their differences within rtol.
    hx = _hexdoubles( values )
    if not hx:
        return []
    return _strquery( [ 'util', 'numfmt', repr( float( rtol ) ),
                        '1' if is_grid else '0',
                        '1' if strip_leading_zero else '0',
                        str( int( max_denominator ) ), hx ] ).split( ' ' )

def _flat_values( values ):
    out = []
    for v in values:
        if hasattr( v, '__len__' ) and not isinstance( v, str ):
            out += _flat_values( v )
        else:
            out.append( v )
    return out

def fmt_value_rtol( x, rtol, *, strip_leading_zero = False,
                    max_denominator = 0 ):
    #Text for x as from fmt_vector_rtol.
    return fmt_vector_rtol( [ x ], rtol,
                            strip_leading_zero = strip_leading_zero,
                            max_denominator = max_denominator )[0]

def format_chemform( chemform ):
    #Formula like "Al2O3" from a chemform like [('Al',2),('O',3)], with
    #duplicates merged, sorted by the Hill system, and counts divided by their
    #gcd or scaled to integers where that is shorter (e.g. Al0.5O1.5 becomes
    #AlO3). Implemented in formatChemicalFormula in NCAtomUtils.hh.
    cf = list( chemform )
    if not cf:
        return ''
    from ._miscimpl import evalquery
    return evalquery( [ 'util', 'chemform',
                        _hexdoubles( [ float( c ) for _, c in cf ] ) ]
                      + [ str( n ) for n, _ in cf ],
                      unpack = True, readonly = False, huge_arrays = False )

def _frexp10(x):
    import math
    exp = math.floor(math.log10(abs(x)))
    return x / 10**exp, exp

def _latex_format(x):
    if len(f'{x:f}')<6:
        return f'{x:f}'
    b,e = _frexp10(x)
    e=f'10^{e}'
    if b==1:
        return e
    return f'{b:g}'+r'\cdot'+e
