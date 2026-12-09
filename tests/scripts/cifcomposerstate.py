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

# NEEDS: numpy spglib

# The NCMATComposer state of CIF data from C++ must be identical to that of an
# NCMATComposer set up with its public methods (cf.
# NCTestUtils/cifcomposerstate.py), for the CIF files in tests/data and a
# selection of the synthetic ones.

import NCTestUtils.cifcomposerstate as cc
import NCTestUtils.cifsynth as cs

if __name__ == '__main__':
    cc.run( cc.data_files() + [ f for f in cs.all_files()
                                if f.name in cs.short_test_files ] )
