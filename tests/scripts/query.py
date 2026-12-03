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

import NCTestUtils.enable_fpe # noqa F401
import NCTestUtils.stabilise_ncpprint # noqa F401
import NCrystalDev.cli as nc_cli
from NCrystalDev.exceptions import NCBadInput
from NCTestUtils.env import ncsetenv
from NCTestUtils.common import ensure_error
from argparse import ArgumentError
import shlex
import pathlib
from NCrystalDev.misc import evaluate_query as ncquery

def rawlist( *items ):
    #The items joined by "@" in one raw argument (cf. the sgsym queries):
    return [ 'RAWDATA', '@'.join( items ) ]

def safefmt(s):
    return str(s).encode('unicode_escape').decode('utf-8')

def test(*query):
    print()

    print(f">>> Sending query: {[safefmt(e) for e in query]!r}")
    r = ncquery(query)
    import pprint
    pprint.pprint(r)

def test_cli( *args ):
    print(f"============= CLI >>{shlex.join(safefmt(a) for a in args)}"
          "<< ====================")
    nc_cli.run('query',*args)
    print("===========================================")

def test_matcfg():
    #Raw data can follow a "RAWDATA" argument, exempting it from the
    #character restrictions on query strings:
    from NCrystalDev.misc import evaluate_query
    data = ( 'NCMAT v7\n# Comment with forbidden chars "#<>&;" and a NCRYSTALMATCFG[temp=20K]\n'
             '@CELL\n  cubic 4.04958\n@SPACEGROUP\n  225\n'
             '@ATOMPOSITIONS\n  Al 0 0 0\n  Al 0 0.5 0.5\n'
             '  Al 0.5 0 0.5\n  Al 0.5 0.5 0\n'
             '@DEBYETEMPERATURE\n  Al   410.4\n' )
    for name in ('','my #data.ncmat'):
        d = evaluate_query(['matcfg','decodedata','ncmat','vdoslux=1',
                            'RAWDATA',name,'RAWDATA',data])
        print('decodedata:',d['data_name'],d['textdata_name'],d['pars'])
    with ensure_error(NCBadInput,
                      'Forbidden character "#" in query! Problem found in:'
                      ' "#x"'):
        evaluate_query(['matcfg','decodedata','ncmat','','RAWDATA','',
                        'NOTRAWDATA','#x'])
    with ensure_error(NCBadInput,
                      'Forbidden character "#" in query! Problem found in:'
                      ' "#"'):
        evaluate_query(['matcfg','decode','RAWDATA','x','#'])
    with ensure_error(NCBadInput,
                      'Invalid matcfg JSON query: ["matcfg","decode"]'
                      ' (correct usage: ["matcfg","decode",CFGSTR])'):
        evaluate_query(['matcfg','decode'])
    with ensure_error(NCBadInput,
                      'Invalid matcfg JSON query: ["matcfg","doc","x"]'
                      ' (correct usage: ["matcfg","doc",MODE] with MODE'
                      ' "full", "short" or "json")'):
        evaluate_query(['matcfg','doc','x'])

def main():
    from NCrystalDev._common import print
    ncsetenv('FIX_QUERY_VERSION_FOR_TESTS','1')

    with ensure_error(NCBadInput,
                      'Missing or empty query'):
        test()
    with ensure_error(NCBadInput,
                      'Invalid JSON query key: "foo"'):
        test('foo')

    with ensure_error(NCBadInput,
                      'Invalid JSON query key: ""'):
        test('')
    with ensure_error(NCBadInput,
                      'Invalid MiniMC JSON query: ["mmc",""]'):
        test('mmc','')

    with ensure_error(NCBadInput,
                      'Query items can not start with a "-" character.'
                      ' Problem found in: "-bla"'):
        test('mmc','-bla')
    with ensure_error(NCBadInput,
                      'Query items can not start with a "-" character.'
                      ' Problem found in: "-bla"'):
        test('mmc','-bla')
    with ensure_error(NCBadInput,
                      'Query items can not start with a "-" character.'
                      ' Problem found in: " -bla"'):
        test('mmc',' -bla')
    with ensure_error(NCBadInput,
                      'Invalid MiniMC JSON query: ["mmc","bla-bla"]'):
        test('mmc','bla-bla')

    with ensure_error(NCBadInput,
                      "Invalid query (not all entries are strings):"
                      " ('foo', 117)"):
        test('foo',117)

    #An argument following "RAWDATA" is exempt from the character checks (so
    #here the query fails later, on the argument count):
    with ensure_error(NCBadInput,
                      'Forbidden character "#" in query! Problem found in:'
                      ' "#"'):
        test('util','wl2ekin','#')
    with ensure_error(NCBadInput,'Invalid util query: ["util","wl2ekin",'
                      '"RAWDATA","#"] (correct usage: ["util","wl2ekin",'
                      'VALUE_ANGSTROM])'):
        test('util','wl2ekin','RAWDATA','#')

    for a in ('bar'+'\x07','\x07','\x07\x07','\x07'+'bar'):
        with ensure_error(NCBadInput,
                          'Can not use character 0x07 (ASCII BEL) in JSON'
                          ' query strings'):
            test('foo',a)

    test_cli('--help')
    test_cli('version')
    test_cli('version','-j')
    fn = 'tmp_test_file.json'
    if pathlib.Path(fn).exists():
        pathlib.Path(fn).unlink()
    test_cli('version','-o',fn)
    print(f"Contents of {fn}:",'='*40)
    print(pathlib.Path(fn).read_text())
    with ensure_error(RuntimeError,
                      'File already exists (use --force to overwrite):'
                      ' tmp_test_file.json'):
        test_cli('list','-o',fn)

    test_cli('list','-o',fn,'--force')
    print(f"Contents of {fn}:",'='*40)
    print(pathlib.Path(fn).read_text())

    with ensure_error(NCBadInput,
                      'Invalid JSON query key: "foo"'):
        test_cli('foo')

    test_cli('list')
    test_cli('mmc','list')
    test_cli('util','list')
    test_cli('sab','list')
    test_cli('vdos','list')
    test_cli('matcfg','list')
    test_cli('matcfg','normalise','stdlib::Al_sg225.ncmat ; temp = 20C')
    test_matcfg()
    for k in ('sab','vdos'):
        with ensure_error(NCBadInput,
                          f'Invalid {k.upper()} JSON query: ["{k}","list","x"]'
                          f' (no arguments should come after: ["{k}","list"])'):
            test(k,'list','x')
    with ensure_error(NCBadInput,
                      'Invalid SAB JSON query: ["sab","surveyor","@1@2@x","@1@2"]'
                      ' (correct usage: ["sab","surveyor",ALPHAGRID,BETAGRID],'
                      " with grids encoded as '@val1@..@valn')"):
        test('sab','surveyor','@1@2@x','@1@2')
    test_atomsites()
    test_cli('util','wl2ekin','1.8')
    test_cli('util','ekin2wl','0.025')
    test_cli('util','eqrefl','relaxed','149','1,2,3','1,1,0')
    test_cli('util','eqrefl','relaxed','150','1,2,3','1,1,0')
    test_cli('util','eqrefl','strict','166:r','1,2,3','1,1,0')
    test_cli('sgsym','info','strict','166:r')
    test_cli('sgsym','info','strict','62:cab')
    test_cli('sgsym','info','relaxed','1')
    test_cli('sgsym','info','relaxed','227')#(default setting)
    with ensure_error(NCBadInput,'Invalid sgsym query: ["sgsym","info"]'
                      ' (correct usage: ["sgsym","info","strict|relaxed",SG])'):
        test_cli('sgsym','info')
    with ensure_error(NCBadInput,'Invalid space group specification: "227" (space'
                      ' group 227 has several settings, so one of them must be'
                      ' specified: 227:1 (default), 227:2)'):
        test_cli('sgsym','info','strict','227')
    test_cli('sgsym','list')
    #Settings from operations and symbols:
    test_cli('sgsym','fromops',*rawlist('x,y,z','-x,-y,-z'))
    test_cli('sgsym','fromops',*rawlist('x,y,z','-x+1/2,-y+1/2,-z+1/2'))#(origin shift)
    test_cli('sgsym','fromhall','RAWDATA','-P 2ybc')
    test_cli('sgsym','fromhm','RAWDATA','P 21/c')
    test_cli('sgsym','fromhm','RAWDATA','R -3 m')
    test_cli('sgsym','fromhm','RAWDATA','C m c e')
    test_cli('sgsym','fromhm','RAWDATA','C -1')#(no tabulated setting)
    #Cell parameters snapped to the constraints of a setting (printed values
    #with rounding errors with lenient tolerances):
    def cellargs( *v ):
        return [ 'RAWDATA', ','.join( v ) ]
    test_cli('sgsym','cell','lenient','0','225',*cellargs('4.123(2)','4.124','4.1234','90','90.0','90'))
    test_cli('sgsym','cell','strict','1','194',*cellargs('3','3','5','90','90','120'))
    test_cli('sgsym','cell','strict','0','225',*cellargs('4.123','4.124','4.123','90','90','90'))
    with ensure_error(NCBadInput,'Lattice parameters a and b must be equal for'
                      ' this space group (got a=4.123 and b=4.124)'):
        test_cli('sgsym','cell','strict','1','225',*cellargs('4.123','4.124','4.123','90','90','90'))
    cellusage = ( ' (correct usage: ["sgsym","cell","strict|lenient",0|1,SG,'
                  '"RAWDATA","a,b,c,alpha,beta,gamma"])' )
    with ensure_error(NCBadInput,'Invalid sgsym query: ["sgsym","cell","lenient",'
                      '"0","225","4.1,4.1,4.1,90,90,90"]' + cellusage):
        test_cli('sgsym','cell','lenient','0','225','4.1,4.1,4.1,90,90,90')
    with ensure_error(NCBadInput,'Invalid sgsym query: ["sgsym","cell","lenient",'
                      '"0","225","RAWDATA","4.1,4.1,4.1,90,90"]' + cellusage):
        test_cli('sgsym','cell','lenient','0','225',*cellargs('4.1','4.1','4.1','90','90'))
    with ensure_error(NCBadInput,'Invalid sgsym query: ["sgsym","cell","lenient",'
                      '"0","225","RAWDATA","4.1,4.1,4.1,90,90,x"]' + cellusage):
        test_cli('sgsym','cell','lenient','0','225',*cellargs('4.1','4.1','4.1','90','90','x'))
    with ensure_error(NCBadInput,'Invalid sgsym query: ["sgsym","cell","lenient",'
                      '"2","225","RAWDATA","4.1,4.1,4.1,90,90,90"]' + cellusage):
        test_cli('sgsym','cell','lenient','2','225',*cellargs('4.1','4.1','4.1','90','90','90'))
    with ensure_error(NCBadInput,'Invalid sgsym query: ["sgsym","fromhm"]'
                      ' (correct usage: ["sgsym","fromhm","RAWDATA",SYMBOL])'):
        test_cli('sgsym','fromhm')
    with ensure_error(NCBadInput,'Invalid sgsym query: ["sgsym","foo"]'
                      ' (unknown key)'):
        test_cli('sgsym','foo')

    with ensure_error(ArgumentError,
                      'the following arguments are required: STR'):
        test_cli()
    with ensure_error(NCBadInput,
                      'Invalid JSON query key: "foo"'):
        test_cli('foo')
    with ensure_error(NCBadInput,
                      'Invalid JSON query key: ""'):
        test_cli('')

    with ensure_error(NCBadInput,
                      'Invalid JSON query key: ""'):
        test_cli('')
    with ensure_error(NCBadInput,
                      'Invalid MiniMC JSON query: ["mmc",""]'):
        test_cli('mmc','')

    with ensure_error(NCBadInput,
                      'Query items can not start with a "-" character.'
                      ' Problem found in: " -bla"'):
        test_cli('mmc',' -bla')

    with ensure_error(NCBadInput,
                      'Invalid MiniMC JSON query: ["mmc","bla-bla"]'):
        test_cli('mmc','bla-bla')

    for a in ('bar'+'\x07','\x07','\x07\x07','\x07'+'bar'):
        with ensure_error(NCBadInput,
                          'Can not use character 0x07 (ASCII BEL) in JSON'
                          ' query strings'):
            test_cli('foo',a)

    test_huge_arrays()
    test_info_queries()

def test_info_queries():
    #Object queries on an Info object (cached, shared results):
    import pprint

    import NCrystalDev as NC
    info = NC.createInfo('Al_sg225.ncmat;dcutoff=0.5')
    print(">>> Info query ['list']:")
    pprint.pprint( info._query('list') )
    print(">>> Info query ['structure']:")
    pprint.pprint( info._query('structure') )
    assert info._query('structure') is info.structure_info
    assert info._query('structure') is info.getStructureInfo()
    diamond2 = [ '1/8 1/8 1/8', '1/8 5/8 5/8', '5/8 1/8 5/8', '5/8 5/8 1/8',
                 '7/8 7/8 7/8', '7/8 3/8 3/8', '3/8 7/8 3/8', '3/8 3/8 7/8' ]
    for name, sg, pos, angles in [ ( 'origin2', 227, diamond2, '90 90 90' ),
                                   ( 'rhombo', 166, ['0 0 0'], '60 60 60' ) ]:
        atoms = '\n'.join( f'  Si {p}' for p in pos )
        NC.registerInMemoryFileData( f'{name}.ncmat', f"""NCMAT v7
@CELL
  lengths 5 5 5
  angles {angles}
@SPACEGROUP
  {sg}
@ATOMPOSITIONS
{atoms}
@DYNINFO
  element Si
  fraction 1
  type vdosdebye
  debye_temp 400
""")
        si = NC.createInfo(f'{name}.ncmat;inelas=0').structure_info
        print( f">>> {name}: spacegroup {si['spacegroup']}"
               f" setting {si['spacegroup_setting']}" )
    gas = NC.createInfo('freegas::Ar/1e-3perAa3')
    assert not gas.hasStructureInfo() and gas._query('structure') is None
    with ensure_error(NCBadInput,
                      'Invalid Info JSON query key: "foo"'):
        info._query('foo')
    with ensure_error(NCBadInput,
                      'Invalid Info JSON query (no arguments should'
                      ' follow key "structure")'):
        info._query('structure','bar')

def test_huge_arrays():
    #In the mode where huge arrays are transferred separately from the JSON
    #data, arrays which are never collected must be discarded when caches are
    #cleared, and when the mode is enabled the next time.
    import json

    from NCrystalDev._chooks import _get_raw_cfcts
    from NCrystalDev.core import clearCaches
    rawfct = _get_raw_cfcts()
    query = [ 'sab', 'sglcell', '@40.0', '@158.28456094789',
              '@160.60010716438572', '@-2.2701714000978403e-14',
              '@-2.120250108329995e-17', '@0.02833179339754119',
              '@0.027532855700519738', '@0.027532855700519426',
              '@0.026748257342144074', '3', '12462' ]
    def find_keys( data ):
        if isinstance( data, dict ):
            data = list( data.values() )
        if isinstance( data, list ):
            return [ k for e in data for k in find_keys(e) ]
        is_key = ( isinstance( data, str )
                   and data.startswith('__ncrystal__dblarray::') )
        return [ data ] if is_key else []
    def query_without_collecting():
        rawfct['enablejsonarr'](True)
        res = rawfct['jsonquery'](query)
        rawfct['enablejsonarr'](False)
        keys = find_keys( json.loads( res ) )
        assert len(keys) >= 2
        return keys
    print()
    keys = query_without_collecting()
    assert len( rawfct['getjsonarr']( keys[0] ) ) > 0
    print("Collected huge array")
    clearCaches()
    def errmsg( key ):
        return 'Invalid key for JSON Huge Vector: "{}"'.format(
            key.split('::')[1] )
    with ensure_error(NCBadInput,errmsg(keys[1])):
        rawfct['getjsonarr']( keys[1] )
    keys = query_without_collecting()
    rawfct['enablejsonarr'](True)
    rawfct['enablejsonarr'](False)
    with ensure_error(NCBadInput,errmsg(keys[0])):
        rawfct['getjsonarr']( keys[0] )
    res = ncquery( query, huge_arrays = True )
    assert not find_keys( res )
    print("Normal query with huge arrays worked afterwards")


def test_atomsites():
    #["sgsym","positions",...] expands sites, ["sgsym","sites",...]
    #groups positions into sites (diamond in origin choice 2):
    site = 'Si,0.125,0.125,0.125'
    cell = '5.43,5.43,5.43,90,90,90'
    r = ncquery( [ 'sgsym', 'positions','strict','227:2','strict',cell,site] )
    print( f'227:2 site {site} -> {len(r)} positions' )
    assert len(r) == 8
    pos = [ f'{lbl},{x!r},{y!r},{z!r}' for lbl,(x,y,z) in r ]
    test( 'sgsym','sites','strict','227:2','strict',cell,*pos )
    #Relaxed: the setting is deduced from the positions:
    r = ncquery( [ 'sgsym', 'sites','relaxed','227','strict',cell,*pos] )
    print( 'relaxed 227 -> setting', r['spacegroup_setting'] )
    assert r['spacegroup_setting'] == '227:2'
    with ensure_error( NCBadInput, 'Atom positions are not consistent with'
                       ' space group 227:1 (largest deviation of a symmetry'
                       ' image from an atom of the same type: 0.25 in'
                       ' fractional coordinates)' ):
        ncquery( [ 'sgsym', 'sites','strict','227:1','strict',cell,*pos] )
    with ensure_error( NCBadInput, 'Invalid sgsym query: ["sgsym","sites",'
                       '"227:2","Si,0.125,0.125,0.125"] (correct usage:'
                       ' ["sgsym","sites","strict|relaxed",SG,"strict|lenient",'
                       '"a,b,c,alpha,beta,gamma","lbl,x,y,z[,occupancy]",...])' ):
        ncquery( [ 'sgsym', 'sites','227:2',site] )
    #A split site (two copies 0.054 Aa apart, about a mirror plane of Pm):
    r = ncquery( [ 'sgsym', 'positions','strict','6:b','lenient',
                   '5,5.4,6,90,90,90','O,0.1,0.005,0.2,0.5' ] )
    print( f'6:b split site with occupancy 0.5 -> {len(r)} positions' )
    with ensure_error( NCBadInput, 'At most one of the 2 symmetry-equivalent'
                       ' positions of the site (0.1, 0.005, 0.2) within 0.5 Aa'
                       ' (the closest 0.054 Aa apart) can be occupied, so its'
                       ' occupancy must be at most 1/2 (got 1). For sites on'
                       ' special positions, specify coordinates with'
                       ' sufficient precision, preferably as exact fractions'
                       ' like 1/3.' ):
        ncquery( [ 'sgsym', 'positions','strict','6:b','lenient',
                   '5,5.4,6,90,90,90','O,0.1,0.005,0.2' ] )

if __name__ == '__main__':
    main()
