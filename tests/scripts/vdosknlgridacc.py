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

# NEEDS: numpy

# Accuracy of VDOS kernel grids (see NCTestUtils/knlgridacc.py): a light and a
# heavy Debye model, and a real hydrogen VDOS at low temperature.

import NCTestUtils.knlgridacc as kga

if __name__ == '__main__':
    kga.run( 'vdosknlgridacc',
             [ kga.debye_case( 'H', 600, 293.15 ),
               kga.debye_case( 'Pb', 100, 20 ),
               kga.stdlib_case( 'Polyethylene_CH2.ncmat', 'H', 20 ) ],
             luxes = ( 1, 3 ) )
