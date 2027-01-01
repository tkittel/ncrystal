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

# NEEDS: numpy

import NCTestUtils.enable_fpe # noqa F401
import gc
import numpy as np
import NCrystalDev as NC
from NCrystalDev.misc import evaluate_query as q
from NCrystalDev._queryhandle import QueryHandle
import NCrystalDev._hklobjects as hklobj
from NCrystalDev._miscimpl import evalquery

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
    return info_from_matcfg( [ cfgstr ] )

def createdirect( data, datatype, cfgstr ):
    return info_from_matcfg( [ cfgstr, data, datatype ] )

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

#Key "atomdatatable" and the ["atomdb","atomdata",...] query, compared with
#the AtomData objects of the Info class:
def adfields( ad ):
    return { 'mass': ad.averageMassAMU(), 'cohsl_fm': ad.coherentScatLenFM(),
             'cohxs': ad.coherentXS(),
             'incxs': ad.incoherentXS(), 'absxs': ad.captureXS(),
             'z': ad.Z(), 'a': ad.A(), 'description': ad.description(False) }

def entry_same( tab, idx, ad ):
    e = tab['entries'][idx]
    if { k:v for k,v in e.items() if k != 'componentidxs' } != adfields( ad ):
        return False
    if len( e['componentidxs'] ) != ad.nComponents():
        return False
    return all( fr == c.fraction and entry_same( tab, ci, c.data )
                for (fr,ci),c in zip( e['componentidxs'], ad.components ) )

for cfg in ( 'Al2O3_sg167_Corundum.ncmat',
             'solid::B4C/2.52gcm3/B_is_0.95_B10_0.05_B11',
             'phases<0.4*Al_sg225.ncmat&0.6*solid::Cu/8.9gcm3>' ):
    hc = create( cfg )
    info = NC.createInfo( cfg )
    tab = iq( hc, 'atomdatatable' )
    print( f'{cfg}:' )
    for i,e in enumerate( tab['entries'] ):
        print( f'   entry {i}:', fmtv( e ) )
    print( '   atomindices:', fmtv( tab['atomindices'] ) )
    ok = all( entry_same( tab, e['atomdataidx'], info._provideAtomData( ai ) )
              and e['label'] == info._provideAtomData( ai ).displayLabel()
              for ai,e in enumerate( tab['atomindices'] ) )
    print( '   atomindices same as Info AtomData:', ok )
    comp = iq( hc, 'composition' )
    print( '   composition:', fmtv( comp ) )
    print( '   composition same as Info:',
           len( comp ) == len( info.composition )
           and all( c['fraction'] == fr
                    and entry_same( tab, c['atomdataidx'], ad )
                    for c,(fr,ad) in zip( comp, info.composition ) ) )
    hc.release()
del info

for args in ( [ 'Al' ], [ 'D' ], [ 'B10' ], [ '1', '2' ], [ '13', '0' ] ):
    r = q( [ 'atomdb', 'atomdata', *args ] )
    ad = NC.atomDB( *[ ( int(a) if a.isdigit() else a ) for a in args ] )
    same = ( { k:v for k,v in r.items() if k != 'components' } == adfields( ad )
             and r['components'] == [] )
    print( f'atomdb {args}:', fmtv( r ), 'same:', same )
show( 'atomdb unknown', q, [ 'atomdb', 'atomdata', 'Xx' ] )
show( 'atomdb unknown Z,A', q, [ 'atomdb', 'atomdata', '200', '0' ] )
show( 'atomdb bad usage', q, [ 'atomdb', 'foo', 'Al' ] )
show( 'atomdb bad Z', q, [ 'atomdb', 'atomdata', 'x', '0' ] )

#Keys "atominfos" and "atompositions", compared with the AtomInfo objects:
for cfg in ( 'Al2O3_sg167_Corundum.ncmat', 'C_sg194_pyrolytic_graphite.ncmat',
             'gasmix::air' ):
    hc = create( cfg )
    info = NC.createInfo( cfg )
    ais = iq( hc, 'atominfos' )
    print( f'{cfg}:' )
    print( '   atominfos:', fmtv( ais ) )
    if ais is None:
        print( '   same as Info:', not info.hasAtomInfo() )
    else:
        ok = len( ais ) == len( info.atominfos )
        for i,(e,ai) in enumerate( zip( ais, info.atominfos ) ):
            pos = iq( hc, 'atompositions', str(i) )
            ok = ok and ( e['atomindex'] == ai.atomIndex
                          and e['npositions'] == ai.numberOfPositions
                          and e['nsites'] == ( None if ai.sites is None
                                               else len( ai.sites ) )
                          and e['occupancy'] == ai.occupancy
                          and e['debyetemp'] == ai.debyeTemperature
                          and e['msd'] == ai.msd
                          and [ tuple(pos[3*j:3*j+3])
                                for j in range( len(pos)//3 ) ]
                          == list( ai.positions ) )
        print( '   same as Info:', ok )
    hc.release()
del info
show( 'atompositions bad index', iq, h, 'atompositions', '9' )
show( 'atompositions missing index', iq, h, 'atompositions' )

#Keys "dyninfos" and "vdos", compared with the DynamicInfo objects:
tnames = { 'DI_Sterile':'sterile', 'DI_FreeGas':'freegas',
           'DI_ScatKnlDirect':'scatknl', 'DI_VDOS':'vdos',
           'DI_VDOSDebye':'vdosdebye' }
for cfg in ( 'Al_sg225.ncmat', 'LiquidWaterH2O_T293.6K.ncmat',
             'solid::B4C/2.5gcm3', 'void.ncmat' ):
    hc = create( cfg )
    info = NC.createInfo( cfg )
    dis = iq( hc, 'dyninfos' )
    print( f'{cfg}:' )
    print( '   dyninfos:', fmtv( dis ) )
    ok = len( dis ) == len( info.dyninfos )
    for i,(e,di) in enumerate( zip( dis, info.dyninfos ) ):
        ok = ok and ( e['atomindex'] == di._atomidx
                      and e['fraction'] == di.fraction
                      and e['temperature'] == di.temperature
                      and e['type'] == tnames[di.__class__.__name__]
                      and e['debyetemp'] == ( di.debyeTemperature()
                                              if e['type'] == 'vdosdebye'
                                              else None ) )
        if e['type'] == 'vdos':
            vi, vr = ( evalquery( [ 'infohandle', hc.hid(), 'vdos', str(i),
                                    mode ], unpack = True, readonly = False,
                                  huge_arrays = True )
                       for mode in ( 'input', 'regularised' ) )
            print( f'   vdos {i}: input npts={len(vi["density"])},'
                   f' regularised npts={len(vr["density"])}' )
            ok = ok and ( np.array_equal( vi['egrid'], di.vdosOrigEgrid() )
                          and np.array_equal( vi['density'],
                                              di.vdosOrigDensity() )
                          and tuple( vr['egrid'] ) == tuple( di.vdos_egrid )
                          and np.array_equal( vr['density'],
                                              di.vdos_density ) )
        if e['type'] == 'scatknl':
            show( '   kernel with VDOSLUX', iq, hc, 'kernel', str(i), '3', '0',
                  '' )
    print( '   same as Info:', ok )
    hc.release()
del info
hw = create( 'LiquidWaterH2O_T293.6K.ncmat' )
show( 'vdos of non-vdos entry', iq, hw, 'vdos', '0', 'input' )
hw.release()
show( 'vdos bad mode', iq, h, 'vdos', '0', 'foo' )
show( 'vdos bad index', iq, h, 'vdos', '9', 'input' )

#Keys "hklinfo", "hkl" and "hklindices", compared with Info.hklList:
nosg = '''NCMAT v1
@CELL
    lengths 4.04958 4.04958 4.04958
    angles 90. 90. 90.
@ATOMPOSITIONS
    Al 0. 0.5 0.5
    Al 0. 0. 0.
    Al 0.5 0.5 0.
    Al 0.5 0. 0.5
@DEBYETEMPERATURE
    Al   410.3542
'''
def hq( hc, key, *args ):
    return evalquery( [ 'infohandle', hc.hid(), key, *args ], unpack = True,
                      readonly = False, huge_arrays = True )
for title, hc, info in [
        ( 'Al', create( 'Al_sg225.ncmat;dcutoff=0.5' ),
          NC.createInfo( 'Al_sg225.ncmat;dcutoff=0.5' ) ),
        ( 'Al without spacegroup', createdirect( nosg, 'ncmat', 'dcutoff=0.5' ),
          NC.directMultiCreate( nosg, 'dcutoff=0.5' ).info ) ]:
    r = dict( hq( hc, 'hklinfo' ), **hq( hc, 'hkl', '0', '1000000' ) )
    g = r.pop('groups')
    n = r['ngroups']
    print( f'{title}: {fmtv(r)}' )
    ref = list( info.hklList() )
    refall = list( info.hklList( all_indices = True ) )
    ok = ( len(g) == 6*n == 6*len(ref)
           and r['infotype'] == info.hklInfoType().name.lower()
           and r['dlower'] == info.hklDLower()
           and r['dupper'] == info.hklDUpper()
           and all( tuple(g[6*i:6*i+6]) == tuple(e) for i,e in enumerate(ref) ) )
    hi = hq( hc, 'hklindices', '0', str(n) )
    offset = 0
    for hh,kk,ll,mult,_,_ in refall:
        m = mult // 2
        v = hi[3*offset:3*(offset+m)]
        ok = ok and ( list(v[0::3]) == list(hh) and list(v[1::3]) == list(kk)
                      and list(v[2::3]) == list(ll) )
        offset += m
    ok = ok and len(hi) == 3*offset
    #Slices give the same values:
    for first,nsl in ( (0,1), (1,3), (n-2,100), (n,5) ):
        gs = hq( hc, 'hkl', str(first), str(nsl) )['groups']
        ok = ok and list(gs) == list(g[6*first:6*(first+nsl)])
        hs = hq( hc, 'hklindices', str(first), str(nsl) )
        nskip = sum( e[3]//2 for e in ref[:first] )
        ntake = sum( e[3]//2 for e in ref[first:first+nsl] )
        ok = ok and list(hs) == list(hi[3*nskip:3*(nskip+ntake)])
    print( '   same as Info:', ok )
    show( '   hkl bad first', hq, hc, 'hkl', str(n+1), '1' )
    show( '   hkl one argument', hq, hc, 'hkl', '0' )
    show( '   hkl no arguments', hq, hc, 'hkl' )
    print( '   hkl count only:', fmtv( hq( hc, 'hkl', '0', '0' ) ) )
    show( '   hklindices no arguments', hq, hc, 'hklindices' )
    hc.release()
del info
#Info.hklList and .hklObjects with start/stop, and with tiny chunks:
def hklrows( info, **kw ):
    return [ ( tuple(hh), tuple(kk), tuple(ll), *e )
             for hh,kk,ll,*e in info.hklList( all_indices = True, **kw ) ]
for cfg in ( 'Al_sg225.ncmat;dcutoff=0.5',
             'Al2O3_sg167_Corundum.ncmat;dcutoff=0.5' ):
    info = NC.createInfo( cfg )
    full, fullnoidx = hklrows( info ), list( info.hklList() )
    n = len( full )
    ok = n == info.nHKL()
    for start, stop in ( (None,None), (0,1), (3,None), (None,5), (-4,-1),
                         (n,None), (5,2) ):
        ok = ok and hklrows( info, start=start, stop=stop ) == full[start:stop]
        ok = ok and ( list( info.hklList( start=start, stop=stop ) )
                      == fullnoidx[start:stop] )
        ok = ok and ( [ e.mult for e in info.hklObjects( start, stop ) ]
                      == [ e[3] for e in full[start:stop] ] )
    orig = hklobj._hkl_chunk_groups, hklobj._hkl_chunk_planes
    hklobj._hkl_chunk_groups, hklobj._hkl_chunk_planes = 3, 5
    ok = ok and hklrows( info ) == full and hklrows( info, start=2 ) == full[2:]
    ok = ok and list( info.hklList() ) == fullnoidx
    hklobj._hkl_chunk_groups, hklobj._hkl_chunk_planes = orig
    print( f'hklList slices and chunks for {cfg} ({n} groups):', ok )
del info

#Keys "customsections", "customsection", "dump" and "dspacing":
custom = nosg.replace( 'NCMAT v1', 'NCMAT v3' ) + '''@CUSTOM_HELLO
  a b   c
  1 2
@CUSTOM_EMPTY
@CUSTOM_HELLO
  second hello
'''
hc = createdirect( custom, 'ncmat', '' )
info = NC.directMultiCreate( custom ).info
cs = iq( hc, 'customsections' )
print( 'customsections:', cs )
csecs = [ ( name, tuple( tuple(e) for e in iq( hc, 'customsection', str(i) ) ) )
          for i,(name,_) in enumerate( cs ) ]
print( 'customsection contents:', csecs )
print( '   same as Info:', tuple( csecs ) == tuple( info.customsections ) )
show( 'customsection bad index', iq, hc, 'customsection', '3' )
print( 'customsections without any:', iq( h, 'customsections' ) )
print( 'dump same as Info:', all( iq( hc, 'dump', str(v) ) == info.dump_str( v )
                                  for v in (0,1,2) ) )
show( 'dump bad verbosity', iq, hc, 'dump', '3' )
print( 'dspacing:', [ fmtv( iq( hc, 'dspacing', *hkl ) )
                      for hkl in ( ('1','1','1'), ('2','0','0'),
                                   ('-1','3','-5') ) ] )
print( '   same as Info:', all( iq( hc, 'dspacing',
                                    str(a), str(b), str(c) )
                                == info.dspacingFromHKL( a, b, c )
                                for a,b,c in ( (1,1,1), (2,0,0), (-1,3,-5) ) ) )
show( 'dspacing bad index', iq, hc, 'dspacing', '1', '1', 'x' )
show( 'dspacing (0,0,0)', iq, hc, 'dspacing', '0', '0', '0' )
hc.release()
del info

hg = create( 'gasmix::air' )
show( 'hklinfo without HKL info', iq, hg, 'hklinfo' )
show( 'hkl without HKL info', iq, hg, 'hkl', '0', '1' )
show( 'dspacing without structure', iq, hg, 'dspacing', '1', '1', '1' )
show( 'hklindices without HKL info', iq, hg, 'hklindices', '0', '1' )
hg.release()

#Warnings (here: an atom slightly off its symmetric position), the same for
#new and cached objects, and for multiphase Info objects also those of the
#phases:
def warnncmat( dev ):
    return ( 'NCMAT v7\n@CELL\n  cubic 4.05\n@SPACEGROUP\n  225\n'
             '@ATOMPOSITIONS\n  Al 0 0 0\n  Al 0 0.5 0.5\n  Al 0.5 0 0.5\n'
             f'  Al 0.5 0.5 {dev}\n@DEBYETEMPERATURE\n  Al 410\n' )
NC.registerInMemoryFileData( 'infohandle_warnA.ncmat', warnncmat( 0.001 ) )
NC.registerInMemoryFileData( 'infohandle_warnB.ncmat', warnncmat( 0.002 ) )
def brief_warnings( h ):
    #The deviations stated in the warnings:
    return [ 'deviation ' + w.split( 'same type: ' )[1].split()[0]
             for w in iq( h, 'warnings' ) ]
for i in range( 2 ):
    with create( 'infohandle_warnA.ncmat' ) as hw:
        print( f'warnings (creation {i+1}):', brief_warnings( hw ) )
with create( 'phases<0.5*infohandle_warnA.ncmat'
             '&0.5*infohandle_warnB.ncmat>' ) as hw:
    print( 'multiphase warnings:', brief_warnings( hw ) )
print( 'warnings without any:', iq( h, 'warnings' ) )
show( 'warnings with extra argument', iq, h, 'warnings', 'x' )

h.release()
hm.release()
gc.collect()
print( 'at end:', ncount() )
