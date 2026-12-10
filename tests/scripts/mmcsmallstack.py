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


# MiniMC runs (with nthreads=1, so in the calling thread) on a thread with a
# small stack, for each kind of geometry and with the standard tallies, so that
# large buffers can not come back on the stack (MiniMC processes neutrons in
# baskets of 4096, so a buffer per basket is 32 KB). In WebAssembly (Pyodide),
# where threads can not be started, they run directly, with its small stack.

import NCTestUtils.enable_fpe # noqa F401
import sys
import threading
from NCrystalDev.misc import evaluate_query as ncquery

#Small, but leaving room for the Python interpreter itself:
stack_kb = 128

geoms = [ 'sphere;r=0.05', 'cyl;r=0.001', 'cyl;r=0.007;dy=0.03',
          'slab;dz=0.1', 'box;dx=0.1;dy=0.2;dz=0.3' ]

def run_all():
    for geom in geoms:
        #Neutrons start outside the volume (z=-0.1), so the distances both
        #into and out of the volume are needed:
        res = ncquery( [ 'mmc', 'run', 'Al_sg225.ncmat', geom,
                         'constant;wl=1.8;z=-0.1;n=20000',
                         'nthreads=1' ] )
        assert res
        print(f'  {geom}: ok',flush=True)

def main():
    if sys.platform == 'emscripten':
        run_all()
        print('MiniMC with a small stack OK')
        return
    threading.stack_size( stack_kb * 1024 )
    done = []
    def target():
        run_all()
        done.append(True)
    t = threading.Thread( target = target )
    t.start()
    t.join()
    threading.stack_size( 0 )
    if not done:
        raise SystemExit('MiniMC failed in the thread')
    print('MiniMC with a small stack OK')

main()
