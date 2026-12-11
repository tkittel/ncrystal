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

# Tests of process query handles: ["createhandle","scatter"|"absorption",...]
# and ["processhandle",ID,KEY,...].

# NEEDS: numpy

import NCTestUtils.enable_fpe # noqa F401
import numpy as np
import NCrystalDev as NC
from NCrystalDev.misc import evaluate_query as q

def show( title, fct, *args ):
    try:
        res = fct( *args )
    except NC.NCException as e:
        res = f'{e.__class__.__name__}: {e}'
    print( f'{title}: {res}' )

def hq( query, arrays ):
    return q( query, arrays, huge_arrays = True )

def matcfg( cfg ):
    return q( [ 'createhandle', 'matcfg', cfg ] )

def release( *ids ):
    for i in ids:
        q( [ 'handle', 'release', i ] )

ekin = np.geomspace( 1e-5, 10.0, 50 )

cfg = 'Al_sg225.ncmat;temp=200K'
m = matcfg( cfg )
hs = q( [ 'createhandle', 'scatter', m ] )
ha = q( [ 'createhandle', 'absorption', m ] )
for title, h, p in [ ( 'scatter', hs, NC.createScatter( cfg ) ),
                     ( 'absorption', ha, NC.createAbsorption( cfg ) ) ]:
    d = q( [ 'processhandle', h, 'describe' ] )
    print( f'{title} describe:', d['name'], d['type'], d['isoriented'],
           d['domain'], 'uid same:', d['uid'] == p.getUniqueID(),
           'details:', sorted( d['details'].keys() )[0:3] )
    xs = hq( [ 'processhandle', h, 'xsect' ], [ ekin ] )
    print( f'{title} xsect same as Python:',
           list( xs ) == list( p.xsect( ekin ) ) )
    hc = q( [ 'processhandle', h, 'clone' ] )
    print( f'{title} clone xsect same:',
           list( hq( [ 'processhandle', hc, 'xsect' ], [ ekin ] ) )
           == list( xs ) )
    release( hc )

cfgsc = ( 'C_sg194_pyrolytic_graphite.ncmat;mos=0.5deg;'
          'dir1=@crys_hkl:0,0,1@lab:0,0,1;dir2=@crys_hkl:1,0,0@lab:1,0,0' )
msc = matcfg( cfgsc )
hsc = q( [ 'createhandle', 'scatter', msc ] )
psc = NC.createScatter( cfgsc )
print( 'single crystal isoriented:',
       q( [ 'processhandle', hsc, 'describe' ] )['isoriented'] )
wl = np.linspace( 1.0, 6.0, 40 )
e = NC.wl2ekin( wl )
dirs = np.asarray( [ ( np.sin( 0.1*i ), 0.0, np.cos( 0.1*i ) )
                     for i in range( len( e ) ) ] )
xs = hq( [ 'processhandle', hsc, 'xsectoriented' ],
         [ e, dirs[:,0], dirs[:,1], dirs[:,2] ] )
ref = [ psc.xsect( ekin = ee, direction = tuple( dd ) )
        for ee, dd in zip( e, dirs ) ]
print( 'oriented xsect same as Python:', list( xs ) == ref )
xs1 = hq( [ 'processhandle', hsc, 'xsectoriented' ],
          [ e, [ 0.0 ], [ 0.0 ], [ 1.0 ] ] )
print( 'oriented xsect with one direction same as Python:',
       list( xs1 ) == [ psc.xsect( ekin = ee, direction = ( 0, 0, 1 ) )
                        for ee in e ] )
show( 'oriented xsect bad direction arrays', hq,
      [ 'processhandle', hsc, 'xsectoriented' ],
      [ e, [ 0.0, 1.0 ], [ 0.0 ], [ 1.0 ] ] )
show( 'oriented xsect with three arrays', hq,
      [ 'processhandle', hsc, 'xsectoriented' ], [ e, [ 0.0 ], [ 0.0 ] ] )

hi = q( [ 'createhandle', 'info', m ] )
show( 'scatter from info handle', q, [ 'createhandle', 'scatter', hi ] )
release( hi )
show( 'xsect without energies', q, [ 'processhandle', hs, 'xsect' ] )
show( 'bad key', q, [ 'processhandle', hs, 'foo' ] )
print( 'warnings without any:', q( [ 'processhandle', hs, 'warnings' ] ) )
#Warnings of the Info (here: an atom slightly off its symmetric position) are
#also those of the processes made from it:
NC.registerInMemoryFileData( 'processhandle_warn.ncmat',
                             'NCMAT v7\n@CELL\n  cubic 4.05\n@SPACEGROUP\n'
                             '  225\n@ATOMPOSITIONS\n  Al 0 0 0\n'
                             '  Al 0 0.5 0.5\n  Al 0.5 0 0.5\n'
                             '  Al 0.5 0.5 0.001\n@DEBYETEMPERATURE\n'
                             '  Al 410\n' )
mw = matcfg( 'processhandle_warn.ncmat' )
for t in ( 'scatter', 'absorption' ):
    hw = q( [ 'createhandle', t, mw ] )
    print( f'{t} warnings:', [ 'deviation ' + w.split( 'same type: ' )[1]
                               .split()[0] for w in
                               q( [ 'processhandle', hw, 'warnings' ] ) ] )
    release( hw )
release( mw )
show( 'matcfg handle as process handle', q, [ 'processhandle', m, 'describe' ] )
release( m, hs, ha, msc, hsc )
print( 'handles left:', q( [ 'handle', 'count' ] ) )
