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

def platform_so_ending():
    import platform
    return '.dylib' if platform.system() == 'Darwin' else '.so'

def pkg_libname( pkgname ):
    libname = f'libPKG__{pkgname}'
    return libname + platform_so_ending()

def test_cfgvars( NC ):
    #Parsing cfg-strings must load plugins, so this comes before anything else
    #loading them:
    from NCrystalDev.cfgstr import decodeCfg, generateCfgStrDoc
    cfg = 'stdlib::Al_sg225.ncmat;dummyplugin.cutoffshape=smooth'
    d = decodeCfg( cfg )
    assert ['dummyplugin.cutoffshape','smooth',True] in d['allpars']
    assert 'dummyplugin.cutoffshape' in generateCfgStrDoc('txt_short')
    try:
        decodeCfg( 'stdlib::Al_sg225.ncmat;dummyplugin.foo=1' )
    except NC.NCBadInput as e:
        print(f'Unknown plugin variable rejected: {e}')
        assert 'are: cutoffshape' in str(e)
    else:
        raise SystemExit('Unknown plugin variable not rejected')
    print('Verified cfg-variable of DummyPlugin.')

def main():
    import os
    pl = os.environ['SBLD_LIB_DIR']+'/'+pkg_libname('NCTestPlugin')
    if not os.path.exists(pl):
        raise SystemExit(f'Not found: {pl}')
    os.environ['NCRYSTALDEV_DEBUG_PLUGIN']='1'
    os.environ['NCRYSTALDEV_PLUGIN_LIST']=pl
    os.environ['NCRYSTALDEV_PLUGIN_RUNTESTS']='1'
    os.environ['NCRYSTALDEV_REQUIRED_PLUGINS']='DummyPlugin'
    pl = os.environ['SBLD_DATA_DIR']+'/NCTestPlugin'
    if not os.path.exists(pl):
        raise SystemExit(f'Not found: {pl}')
    os.environ['NCRYSTALDEV_PLUGIN_DATADIRS']=f'DummyPlugin@{pl}'

    for k,v in os.environ.items():
        if k.startswith('NCRYSTAL'):
            print(k,v)
    import NCrystalDev as NC
    test_cfgvars(NC)
    pls = [e for e in NC.browsePlugins() if e[0]=='DummyPlugin']
    if not pls:
        raise SystemExit('Could not load DummyPlugin as expected')
    assert len(pls) == 1
    print(f'Verified loading of DummyPlugin from {pl}.')
    print('All ok')

if __name__ == '__main__':
    main()
