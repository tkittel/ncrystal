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

# Normalised cfg-strings must be idempotent (normalising twice changes
# nothing) and decode to the same state as the original, also with cfg
# embedded in the data (NCRYSTALMATCFG), pseudo parameters and phases.

import NCTestUtils.enable_fpe # noqa F401
import NCrystalDev as NC
from NCrystalDev.cfgstr import normaliseCfg, decodeCfg

def register( name, embedded ):
    c = NC.NCMATComposer()
    c.set_composition('Al','Al')
    c.set_density(2.7)
    c.set_dyninfo_vdosdebye('Al',300)
    c.register_as(name, embedded or None)

files = {
    'plain.ncmat': '',
    'emb.ncmat': ( 'temp=200K;dcutoff=0.5;vdoslux=1;coh_elas=0;'
                   'inelas=freegas;density=3gcm3;lcaxis=0,0,1' ),
    'emblux.ncmat': 'lux=5;comp=inelas',
}

#Parameters (with values set by the embedded cfg, defaults, pseudo
#parameters, and order dependencies):
snippets = [
    '', 'temp=293.15K', 'temp=-1', 'temp=200K', 'dcutoff=0', 'dcutoff=0.5',
    'lux=3', 'lux=4', 'lux=4;knllux=2', 'knllux=2;lux=4',
    'vdoslux=3;elaslux=3;knllux=3', 'vdoslux=1', 'elaslux=2;vdoslux=2',
    'elaslux=1;vdoslux=2;knllux=3', 'elaslux=2;vdoslux=5;knllux=2',
    'lux=2;vdoslux=1;knllux=1', 'bragg=1', 'bragg=0',
    'elas=0', 'comp=inelas', 'comp=coh_elas,incoh_elas,inelas,sans',
    'coh_elas=1', 'bkgd=0', 'inelas=auto', 'inelas=freegas',
    'density=2x', 'density=2x;density=1.5x', 'density=1gcm3',
    'density=1gcm3;density=2x', 'density=2x;density=1gcm3', 'density=1x',
    'lcaxis=0,0,1', 'dir1avg=@crys_hkl:0,0,1@lab:0,0,1',
]
few = [ '', 'temp=293.15K', 'lux=4', 'knllux=2', 'comp=inelas',
        'density=2x', 'density=1gcm3', 'vdoslux=1' ]
fewer = [ '', 'temp=293.15K', 'lux=4', 'density=2x' ]

def cases():
    for f in files:
        for s in snippets:
            yield ';'.join(e for e in (f,s) if e)
    for s1 in few:
        for s2 in few:
            yield ';'.join(e for e in ('emb.ncmat',s1,s2) if e)
    for s1 in fewer:
        for s2 in fewer:
            for s3 in few:
                p1 = ';'.join(e for e in ('emb.ncmat',s1) if e)
                p2 = ';'.join(e for e in ('emblux.ncmat',s2) if e)
                yield ';'.join(e for e in (f'phases<0.4*{p1}&0.6*{p2}>',s3)
                               if e)
    for s in [ 'phasechoice=0', 'phasechoice=1;temp=300K',
               'phasechoice=0;phasechoice=0', 'density=2x;phasechoice=1' ]:
        yield f'phases<0.4*emb.ncmat&0.6*plain.ncmat>;{s}'

def main():
    for f,e in files.items():
        register(f,e)
    nbad = 0
    for c in cases():
        try:
            n1 = normaliseCfg(c)
        except NC.exceptions.NCException as e:
            print(f'{c!r} -> ERROR: {e}')
            continue
        n2 = normaliseCfg(n1)
        problems = []
        if n2 != n1:
            problems.append(f'not idempotent: {n2!r}')
        d0, d1 = decodeCfg(c), decodeCfg(n1)
        if d0 != d1:
            problems.append('decoded state differs')
        print(f'{c!r} -> {n1!r}')
        for p in problems:
            nbad += 1
            print(f'   PROBLEM: {p}')
    if nbad:
        raise SystemExit(f'Problems found: {nbad}')

if __name__ == '__main__':
    main()
