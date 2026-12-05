#ifndef NCrystal_VDOSCfg_hh
#define NCrystal_VDOSCfg_hh

////////////////////////////////////////////////////////////////////////////////
//                                                                            //
//  This file is part of NCrystal (see https://mctools.github.io/ncrystal/)   //
//                                                                            //
//  Copyright 2015-2026 NCrystal developers                                   //
//                                                                            //
//  Licensed under the Apache License, Version 2.0 (the "License");           //
//  you may not use this file except in compliance with the License.          //
//  You may obtain a copy of the License at                                   //
//                                                                            //
//      http://www.apache.org/licenses/LICENSE-2.0                            //
//                                                                            //
//  Unless required by applicable law or agreed to in writing, software       //
//  distributed under the License is distributed on an "AS IS" BASIS,         //
//  WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.  //
//  See the License for the specific language governing permissions and       //
//  limitations under the License.                                            //
//                                                                            //
////////////////////////////////////////////////////////////////////////////////

#include "NCrystal/internal/vdos/NCVDOSLux.hh"

namespace NCRYSTAL_NAMESPACE {

  namespace VDOS {

    ///////////////////////////////////////////////////////////////////
    // Settings for the VDOS expansion and kernel creation, based on //
    // the luxury level.                                             //
    ///////////////////////////////////////////////////////////////////

    struct Cfg {
      //Relative precision of the ends of the x-range of each phonon order
      //(cf. rangeXNexpMX in NCVDOSUtils.hh). Must be in [1e-13,1e-5].
      double range_accuracy = 1e-13;
    };

    Cfg createConfig( VDOSLux );

  }
}

#endif
