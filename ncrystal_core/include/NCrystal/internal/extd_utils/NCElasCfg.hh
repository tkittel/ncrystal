#ifndef NCrystal_ElasCfg_hh
#define NCrystal_ElasCfg_hh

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

#include "NCrystal/core/NCDefs.hh"

namespace NCRYSTAL_NAMESPACE {

  namespace ElasCfg {

    ////////////////////////////////////////////////////////////////////
    // Settings for the lists of HKL planes of crystals, based on the //
    // elaslux level.                                                 //
    ////////////////////////////////////////////////////////////////////

    struct Cfg {
      //Default values correspond to elaslux=3.

      //Lowest automatic dcutoff value:
      double dcutoff_min = 0.1;

      //Largest allowed omitted fraction of the Bragg cross section at short
      //wavelengths, for automatic dcutoff values (shared between the planes
      //below dcutoff, cf. dcutoffForOmittedBraggFraction in NCFillHKL.hh, and
      //the weakest planes, cf. fsqcut_fraction below):
      double max_omitted_fraction = 1e-3;

      //Soft and hard limits on the time and memory of the HKL list, as
      //estimated by estimateHKLList (cf. NCFillHKL.hh). The hard memory limit
      //is also enforced while filling the list:
      double soft_seconds = 0.1;
      double soft_bytes = 50e6;
      double hard_seconds = 0.5;
      double hard_bytes = 200e6;

      //The weakest planes are omitted while they carry at most this fraction
      //of the Bragg cross section at short wavelengths (cf.
      //FillHKLCfg::fsqcut_fraction in NCFillHKL.hh):
      double fsqcut_fraction = 2e-4;
    };

    Cfg createConfig( int elaslux );

  }
}

#endif
