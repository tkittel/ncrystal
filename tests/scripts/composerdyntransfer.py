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

# Test NCMATComposer.transfer_dyninfo_objects without a mapping (matching by
# element): warnings by default, NCBadInput errors with strict=True, and the
# one-to-one case which works in both modes.

import NCTestUtils.enable_fpe # noqa F401
import NCrystalDev as NC
from NCrystalDev.msg import MsgCtrl

def composer( labels ):
    #Composer with the given labels (label -> composition):
    c = NC.NCMATComposer()
    for lbl, comp in labels.items():
        c.set_composition( lbl, comp )
    return c

def test( descr, labels, source ):
    print( f'{descr}:' )
    for strict in ( False, True ):
        c = composer( labels )
        with MsgCtrl( spy = 'warning', block = 'warning' ) as mc:
            try:
                c.transfer_dyninfo_objects( source, strict = strict )
            except NC.NCBadInput as e:
                print( f'  strict={strict}: NCBadInput: {e}' )
                continue
        print( f'  strict={strict}: transferred,'
               f' {len( mc.warnings )} warning(s)' )
        for msg, _ in mc.warnings:
            print( f'    warning: {msg}' )

corundum = 'stdlib::Al2O3_sg167_Corundum.ncmat'
test( 'one to one', { 'A': 'Al', 'B': 'O' }, corundum )
test( 'two labels of one element', { 'A': 'Al', 'O1': 'O', 'O2': 'O' },
      corundum )
test( 'label of a mixture', { 'A': 'Al', 'B': 'O', 'M': '0.5 Al 0.5 O' },
      corundum )
test( 'label without source entry', { 'A': 'Al', 'B': 'O', 'C': 'Cr' },
      corundum )
test( 'unused source entry', { 'A': 'Al' }, corundum )
info = NC.createInfo( corundum )#(kept alive while its dynamics are used)
src = info.dyninfos
test( 'several source entries for an element', { 'A': 'Al', 'B': 'O' },
      [ src[0], src[0], src[1] ] )
