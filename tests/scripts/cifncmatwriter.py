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

# The NCMAT text of CIF data from the C++ writer and from the NCMATComposer of
# the same CIFLoader must be identical (cf. NCTestUtils/cifncmat.py), for the
# CIF files in tests/data and a selection of the synthetic ones (all of them
# in long_cifncmatwriter.py).

import NCTestUtils.cifncmat as cn
import NCTestUtils.cifsynth as cs

if __name__ == '__main__':
    cn.run( cn.data_files() + [ f for f in cs.all_files()
                                if f.name in cs.short_test_files ] )
