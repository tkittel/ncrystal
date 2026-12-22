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

# Tests of the VDOS analysis queries (VDOSEval and Debye model heat
# capacities and entropies), and of the Python functions using them.

# NEEDS: numpy

import NCTestUtils.enable_fpe # noqa F401
import numpy as np
import NCrystalDev as NC
from NCrystalDev.misc import evaluate_query as q
from NCrystalDev.exceptions import NCBadInput

def fmtv( v ):
    #Floats with %.14g (no ulp noise in the log), recursively:
    if isinstance( v, float ):
        return f'{v:.14g}'
    if isinstance( v, dict ):
        return '{'+', '.join( f'{k}: {fmtv(e)}' for k,e in v.items() )+'}'
    if isinstance( v, list ):
        return '['+', '.join( fmtv(e) for e in v )+']'
    return str(v)

def infoq( info, *query ):
    return q( [ 'infohandle', info._queryhandle_id(), *query ] )

def require_close( a, b, rtol ):
    assert abs( a - b ) <= rtol * abs( b ), (a,b)

def test_info_analyse( cfgstr ):
    print(f'==== Info analyse queries for {cfgstr}')
    info = NC.createInfo( cfgstr )
    for i, di in enumerate( info.dyninfos ):
        t = di.temperature
        try:
            res = infoq( info, 'vdos', str(i), 'analyse', str(t), '10', '1000' )
        except NCBadInput as e:
            print(f'  {i} {di.__class__.__name__}: NCBadInput: {e}')
            continue
        print(f'  {i} {di.__class__.__name__}:')
        for r in res:
            print('    ',fmtv(r))
        #Same as Info at the material temperature:
        ai = di.atominfo
        if ai is not None and ai.msd is not None:
            require_close( res[0]['msd'], ai.msd, 1e-12 )
        if isinstance( di, NC.Info.DI_VDOSDebye ):
            #The Debye model has (almost exactly) the entry's Debye
            #temperature, and the Debye heat capacity and entropy:
            require_close( res[0]['debye_temp'], di.debyeTemperature(), 1e-5 )
            cv = q( [ 'vdos', 'debyecv', str(di.debyeTemperature()),
                      str(t), '10', '1000' ] )
            s = q( [ 'vdos', 'debyeentropy', str(di.debyeTemperature()),
                     str(t), '10', '1000' ] )
            for r, c, e in zip( res, cv, s ):
                require_close( r['cv'], c, 1e-5 )
                require_close( r['entropy'], e, 1e-5 )
        if isinstance( di, NC.Info.DI_VDOS ):
            #Same as the free standing query with the same VDOS:
            egrid, density = di.vdosData()
            g = q( [ 'vdos', 'analyse', str(di.atomData.averageMassAMU()),
                     str(t) ], query_arrays = [ np.asarray( egrid ),
                                                density ] )
            assert g == res[0], (g,res[0])

def test_freestanding():
    print('==== Free standing queries')
    egrid = np.asarray([0.01,0.05])
    density = np.asarray([1.0,4.0,9.0,12.0,10.0])
    for t in ( 1.0, 293.15, 5000.0 ):
        r = q( [ 'vdos', 'analyse', '12.0', str(t) ],
               query_arrays = [ egrid, density ] )
        print(f'  analyse at T={t}:',fmtv(r))
    cv = q( [ 'vdos', 'debyecv', '300', '0', '1', '30', '300',
              '3000' ] )
    print('  debyecv(300K,T=0,1,30,300,3000):',fmtv(cv))
    for t, c in zip( ( 1.0, 30.0, 300.0, 3000.0 ), cv[1:] ):
        td = q( [ 'vdos', 'debyetfromcv', str(t), str(c) ] )
        print(f'  debyetfromcv(T={t},cv={c:.14g}):',fmtv(td))
        require_close( td, 300.0, 1e-9 )
    s = q( [ 'vdos', 'debyeentropy', '300', '0', '1', '30', '300',
             '3000' ] )
    print('  debyeentropy(300K,T=0,1,30,300,3000):',fmtv(s))
    for t, e in zip( ( 1.0, 30.0, 300.0, 3000.0 ), s[1:] ):
        td = q( [ 'vdos', 'debyetfromentropy', str(t), str(e) ] )
        print(f'  debyetfromentropy(T={t},S={e:.14g}):',fmtv(td))
        require_close( td, 300.0, 1e-9 )

def test_errors():
    print('==== Errors')
    egrid = np.asarray([0.01,0.05])
    density = np.asarray([1.0,4.0,9.0,12.0,10.0])
    info = NC.createInfo( 'stdlib::He_Gas_STP.ncmat' )
    for query, arrays in ( ( ['vdos','analyse','12.0'], [egrid,density] ),
                           ( ['vdos','analyse','12.0','300'], None ),
                           ( ['vdos','debyecv','300'], None ),
                           ( ['vdos','debyetfromcv','300'], None ),
                           ( ['vdos','debyetfromcv','300','3'],
                             None ),
                           ( ['vdos','debyeentropy','300'], None ),
                           ( ['vdos','debyetfromentropy','300'], None ),
                           ( ['vdos','debyetfromentropy','300','0'],
                             None ),
                           ( ['vdos','debyetfromentropy','300','1e-30'],
                             None ),
                           ( ['infohandle',info._queryhandle_id(),'vdos','0',
                              'analyse','300'], None ),
                           ( ['infohandle',info._queryhandle_id(),'vdos','0',
                              'analyse'], None ) ):
        try:
            q( query, query_arrays = arrays )
        except NCBadInput as e:
            msg = str(e).replace(info._queryhandle_id(),'<ID>')
            print(f'  NCBadInput: {msg}')
        else:
            raise SystemExit('missing expected error')

def test_python():
    print('==== Python API')
    import NCrystalDev.vdos as ncv
    egrid = np.asarray([0.01,0.05])
    density = np.asarray([1.0,4.0,9.0,12.0,10.0])
    r = ncv.analyseVDOS( 0.01, 0.05, density, 293.15, 12.0 )
    print('  analyseVDOS:',fmtv(r))
    assert r == q( [ 'vdos', 'analyse', '12.0', '293.15' ],
                   query_arrays = [ egrid, density ] )
    cv = ncv.debyeHeatCapacity( debye_temperature = 300, temperature = 30 )
    print(f'  debyeHeatCapacity(300K,T=30K): {cv:.14g}')
    assert cv == q( [ 'vdos', 'debyecv', '300', '30' ] )[0]
    td = ncv.debyeTempFromHeatCapacity( cv = cv, temperature = 30 )
    print(f'  debyeTempFromHeatCapacity: {td:.14g}')
    require_close( td, 300.0, 1e-9 )
    s = ncv.debyeEntropy( debye_temperature = 300, temperature = 30 )
    print(f'  debyeEntropy(300K,T=30K): {s:.14g}')
    assert s == q( [ 'vdos', 'debyeentropy', '300', '30' ] )[0]
    td = ncv.debyeTempFromEntropy( entropy = s, temperature = 30 )
    print(f'  debyeTempFromEntropy: {td:.14g}')
    require_close( td, 300.0, 1e-9 )
    assert NC.debyeEntropy is ncv.debyeEntropy
    assert NC.debyeTempFromEntropy is ncv.debyeTempFromEntropy
    for cfgstr in ( 'stdlib::Al_sg225.ncmat',
                    'stdlib::AcrylicGlass_C5O2H8.ncmat' ):
        info = NC.createInfo( cfgstr )
        for i, di in enumerate( info.dyninfos ):
            if not hasattr( di, 'analyseVDOS' ):
                continue
            t = di.temperature
            assert di.analyseVDOS() == infoq( info, 'vdos', str(i),
                                              'analyse', repr(t) )[0]
            r = di.analyseVDOS( override_temperature = 10 )
            assert r == infoq( info, 'vdos', str(i), 'analyse', '10' )[0]
            print(f'  {cfgstr} {i} {di.__class__.__name__}'
                  ' (override_temperature=10):',fmtv(r))

def main():
    print('vdos list:',q(['vdos','list']))
    test_freestanding()
    test_info_analyse( 'stdlib::Al_sg225.ncmat' )
    test_info_analyse( 'stdlib::AcrylicGlass_C5O2H8.ncmat' )
    test_info_analyse( 'stdlib::LiquidHeavyWaterD2O_T293.6K.ncmat' )
    test_errors()
    test_python()

if __name__ == '__main__':
    main()
