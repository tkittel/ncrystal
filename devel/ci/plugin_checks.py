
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

# CI checks of a plugin of the plugin database, beyond its own tests, for an
# installed plugin and its sources:
#
#  1) The licence text is that of the spdx_license of its database entry
#     (only Apache-2.0 is known).
#  2) No inline assembly in its code, and no downloads in its CMake files.
#  3) The scattering components (comp=...) of each of its data files add up
#     to the total (at lux=2, to be fast).
#  4) Standard library materials still work with the plugin loaded.
#
# Checks needing the WebAssembly build of the ncrystal-datalib website (e.g.
# forbidden calls, JavaScript) are done by the website job of plugindb.yml.
#
# Usage: python plugin_checks.py <pluginname> <plugin-srcdir>

import math
import pathlib
import re
import sys
import time

reporoot = pathlib.Path(__file__).absolute().parent.parent.parent
plugin_name = sys.argv[1]
plugin_src = pathlib.Path(sys.argv[2]).absolute()
problems = []

def problem( msg ):
    print(f'PROBLEM: {msg}', flush=True)
    problems.append(msg)

def normalised_licence( path ):
    # Copyright statements differ between projects, and are left out:
    cr = re.compile( r'^\s*copyright\s*(\(c\)|\u00a9|\d|\[)', re.IGNORECASE )
    lines = [ e for e in path.read_text( errors = 'replace' ).splitlines()
              if not cr.match(e) ]
    return ' '.join( ' '.join(lines).split() )

def check_licence():
    import yaml
    db = yaml.safe_load( ( reporoot / 'devel'
                           / 'plugin_database.yml' ).read_text() )
    spdx = db[plugin_name].get('spdx_license')
    known = { 'Apache-2.0' : reporoot / 'LICENSE' }
    if spdx not in known:
        problem(f'No reference text for spdx_license "{spdx}"')
        return
    f = plugin_src / 'LICENSE'
    if not f.is_file():
        problem('No LICENSE file')
    elif normalised_licence(f) != normalised_licence(known[spdx]):
        problem(f'LICENSE is not the {spdx} text')
    else:
        print(f'Licence is {spdx}')

def check_sources():
    code = re.compile( r'\b(asm|__asm__|__asm)\b\s*(volatile|__volatile__)?'
                       r'\s*[({]' )
    dl = re.compile( r'(?i)\b(ExternalProject_Add|FetchContent_\w+'
                     r'|file\s*\(\s*DOWNLOAD)\b' )
    codeext = { '.cc', '.hh', '.c', '.h', '.cpp', '.hpp', '.cxx', '.hxx',
                '.icc', '.inc', '.ipp', '.tpp' }
    n = 0
    for f in sorted( plugin_src.rglob('*') ):
        rel = f.relative_to(plugin_src)
        if not f.is_file() or any( p.startswith('.') for p in rel.parts ):
            continue
        if f.suffix in codeext:
            pattern, what = code, 'inline assembly'
        elif f.name == 'CMakeLists.txt' or f.suffix == '.cmake':
            pattern, what = dl, 'a download'
        else:
            continue
        n += 1
        for i, line in enumerate( f.read_text( errors = 'replace' )
                                  .splitlines() ):
            if pattern.search(line):
                problem(f'{rel}:{i+1} has {what}: {line.strip()}')
    print(f'Checked {n} source files')

def check_components():
    import NCrystal as NC
    ekin = [ 0.001, 0.0253, 0.1, 1.0 ]
    comps = [ 'coh_elas', 'incoh_elas', 'inelas', 'sans' ]
    def xs( cfgstr ):
        sc = NC.createScatter(cfgstr)
        return [ sc.xsect( ekin = e ) for e in ekin ]
    keys = [ f.fullKey for f in NC.browseFiles( factory = 'plugins' )
             if f.fullKey.startswith(f'plugins::{plugin_name}/') ]
    for key in keys:
        total = xs(f'{key};lux=2')
        parts = [ xs(f'{key};lux=2;comp={c}') for c in comps ]
        for i, e in enumerate(ekin):
            s = sum( p[i] for p in parts )
            if not abs( s - total[i] ) <= 1e-5 * total[i] + 1e-9:
                problem(f'Components of {key} add up to {s:g} barn at {e:g}'
                        f' eV, not {total[i]:g} barn')
    print(f'Checked components of {len(keys)} data files')

def check_stdlib():
    import NCrystal as NC
    for f in [ 'Al_sg225.ncmat', 'Polyethylene_CH2.ncmat' ]:
        sc = NC.createScatter(f'stdlib::{f}')
        v = [ sc.xsect( wl = wl ) for wl in ( 2.0, 5.0 ) ]
        if not all( math.isfinite(x) and x > 0.0 for x in v ):
            problem(f'Cross sections of stdlib::{f} are {v}')
    print('Checked standard library materials')

def main():
    import NCrystal.plugins as P
    if not any( e[0] == plugin_name for e in P.browsePlugins() ):
        raise SystemExit(f'Plugin {plugin_name} is not loaded')
    for check in ( check_licence, check_sources, check_components,
                   check_stdlib ):
        t0 = time.time()
        check()
        print(f'  ({check.__name__} took {time.time()-t0:.1f} s)', flush=True)
    if problems:
        raise SystemExit(f'{len(problems)} problems found with plugin'
                         f' {plugin_name}')
    print(f'All checks of plugin {plugin_name} passed')

if __name__ == '__main__':
    main()
