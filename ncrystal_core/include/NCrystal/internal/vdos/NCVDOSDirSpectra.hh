#ifndef NCrystal_VDOSDirSpectra_hh
#define NCrystal_VDOSDirSpectra_hh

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

#include "NCrystal/interfaces/NCSABData.hh"

namespace NCRYSTAL_NAMESPACE {

  namespace VDOS {

    class DisplacementShapes;

    //Spectra along directions with different mean-squared displacements (msd),
    //for an atom with the spectrum rho(E) and the displacement shapes passed
    //in: one per node of a 3-point createRelativeMsdRule (just rho(E) for
    //isotropic shapes). A direction with relative msd lambda has the spectrum
    //rho(E)*(1+(lambda-1)*t(E)), so the weighted average is rho(E). t(E)
    //follows from the softest direction (largest lambda): it holds a constant
    //fraction of the modes below some energy and none above (as in a crystal
    //with one Debye spectrum per axis), both fixed by its normalisation and
    //msd. If that needs a fraction above 1, the shapes are more anisotropic
    //than the spectrum allows: it then holds all modes below the energy, and
    //the spectra have relative msd values closer to 1 than the nodes
    //(msdFactorsReached is false): 1+(lambda-1)*msdFactorScale, which also
    //holds for any other direction.
    struct DirectionalSpectra final {
      struct Entry final {
        double weight;//of the node (the weights sum to 1)
        double relativeMsd;//lambda of the node
        VDOSData vdos;
      };
      std::vector<Entry> entries;
      bool msdFactorsReached = true;
      double msdFactorScale = 1.0;//in [0,1), unless msdFactorsReached
    };
    DirectionalSpectra createDirectionalSpectra( const VDOSData&,
                                                 const DisplacementShapes& );

  }
}

#endif
