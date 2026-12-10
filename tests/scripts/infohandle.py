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

# Tests of Info query handles (from ["createhandle","info",...]), "phasehandle"
# and the Info keys queried through them.

import NCTestUtils.enable_fpe # noqa F401
import gc
import NCrystalDev as NC
from NCrystalDev.misc import evaluate_query as q
from NCrystalDev._queryhandle import QueryHandle

def count():
    return q( [ 'handle', 'count' ] )

n0 = count()
def ncount():
    return count() - n0

def show( title, fct, *args ):
    try:
        res = fct( *args )
    except NC.NCException as e:
        res = f'{e.__class__.__name__}: {e}'
    print( f'{title}: {res}' )

def info_from_matcfg( matcfgquery ):
    with QueryHandle( q( [ 'createhandle', 'matcfg', *matcfgquery ] ) ) as m:
        return QueryHandle( q( [ 'createhandle', 'info', m.hid() ] ) )

def fmtv( v ):
    #Floats with %.14g (no ulp noise in the log), recursively:
    if isinstance( v, float ):
        return f'{v:.14g}'
    if isinstance( v, dict ):
        return '{'+', '.join( f'{k}: {fmtv(e)}' for k,e in v.items() )+'}'
    if isinstance( v, ( list, tuple ) ):
        return '['+', '.join( fmtv(e) for e in v )+']'
    return str( v )

def tryfct( fct, *args ):
    try:
        return fct( *args )
    except NC.NCException as e:
        return f'{e.__class__.__name__}: {e}'

def create( cfgstr ):
    return info_from_matcfg( [ 'RAWDATA', cfgstr ] )

def createdirect( data, datatype, cfgstr ):
    return info_from_matcfg( [ 'RAWDATA', cfgstr, 'RAWDATA', data, datatype ] )

def iq( h, *query ):
    return q( [ 'infohandle', h.hid(), *query ] )

h = create( 'Al_sg225.ncmat;temp=200K' )
print( 'after create:', ncount() )
s = iq( h, 'structure' )
print( 'structure a:', s['a'], 'spacegroup:', s['spacegroup'] )
h2 = create( 'Al_sg225.ncmat;temp=200K' )
print( 'second handle, same structure:', iq( h2, 'structure' ) == s )
h2.release()

data = NC.createTextData( 'Al_sg225.ncmat' ).rawData
for dt in ( '', 'ncmat' ):
    hd = createdirect( data, dt, 'temp=200K' )
    print( f'createdirect (datatype "{dt}") structure same:',
           iq( hd, 'structure' ) == iq( h, 'structure' ) )
    hd.release()

hm = create( 'phases<0.4*Al_sg225.ncmat&0.6*Cu_sg225.ncmat>' )
show( 'multiphase structure', iq, hm, 'structure' )
for i in range( 2 ):
    hp = QueryHandle( iq( hm, 'phasehandle', str( i ) ) )
    print( f'phase {i} structure a:', iq( hp, 'structure' )['a'] )
    hp.release()

show( 'phasehandle out of range', iq, hm, 'phasehandle', '2' )
show( 'phasehandle bad index', iq, hm, 'phasehandle', 'x' )
show( 'phasehandle single phase', iq, h, 'phasehandle', '0' )
show( 'phasehandle missing index', iq, h, 'phasehandle' )
show( 'createdirect bad datatype', createdirect, data, 'foo', '' )

#Keys "basic", "bulk" and "braggthreshold", compared with the C functions
#used by the Info class:
for cfg in ( 'Al_sg225.ncmat;temp=200K',
             'phases<0.4*Al_sg225.ncmat&0.6*Cu_sg225.ncmat>',
             'gasmix::air', 'LiquidWaterH2O_T293.6K.ncmat',
             'solid::B4C/2.52gcm3' ):
    hc = create( cfg )
    info = NC.createInfo( cfg )
    b = iq( hc, 'basic' )
    bu = iq( hc, 'bulk' )
    bt = tryfct( iq, hc, 'braggthreshold' )
    print( f'{cfg}:' )
    print( '   basic phases:', fmtv( b['phases'] ),
           'density:', fmtv( b['density'] ),
           'numberdensity:', fmtv( b['numberdensity'] ) )
    print( '   bulk:', fmtv( bu ) )
    print( '   braggthreshold:', fmtv( bt ) )
    exp_phases = ( None if info.isSinglePhase()
                   else [ f for f,_ in info.phases ] )
    exp_temp = info.getTemperature() if info.hasTemperature() else None
    ok = ( b['phases'] == exp_phases
           and b['density'] == info.density
           and b['numberdensity'] == info.numberdensity
           and b['uid'] == int( info.uid )
           and b['uid_underlying'] == int( info._getUnderlyingUniqueID() )
           and bu['stateofmatter'] == info.stateOfMatter().name.lower()
           and bu['temperature'] == exp_temp
           and bu['sld'] == info.sld
           and bu['xsect_absorption'] == info.getXSectAbsorption()
           and bu['xsect_free'] == info.getXSectFree()
           and bt == tryfct( info.getBraggThreshold ) )
    print( '   same as Info methods:', ok )
    hc.release()
del info

h.release()
hm.release()
gc.collect()
print( 'at end:', ncount() )
