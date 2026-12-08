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

    //For an atom with an anisotropic displacement tensor, the vibrations
    //along each principal axis of the tensor have their own phonon spectrum.
    //When only a directionally averaged spectrum is available (the plain
    //average of the three, (rho_1+rho_2+rho_3)/3), the following function
    //splits it into the three, so that the mean squared displacement (msd)
    //of axis i is that of the given spectrum times eigenvalues[i] divided by
    //the mean of the eigenvalues.
    //
    //The model applied here is that softer axes (larger msd) hold more of the
    //low-energy modes: the softest axis holds a constant share of the modes
    //below some energy and none above, with the share and the energy fixed by
    //its normalisation and its msd. For a triaxial tensor the middle axis
    //then gets such a share of what is left. The stiffest axis gets the rest.
    //Axes with equal eigenvalues get equal spectra. With this model, the
    //averaged spectrum of a crystal with one Debye spectrum per axis is split
    //into exactly those spectra.
    //
    //If the given spectrum has too few low-energy modes for the msd of an
    //axis (strongly anisotropic tensors, low temperatures), that axis gets
    //all remaining modes up to the energy where it is normalised, and so a
    //smaller msd than asked for. No warning is emitted here: relativeMsd holds
    //the values which were reached.
    struct AxisSpectra {
      //The spectrum of axis i, on the energy grid of the given spectrum:
      std::array<VectD,3> density;
      //The msd of axis i divided by that of the given spectrum (exactly
      //eigenvalues[i] divided by the mean of the eigenvalues, unless some
      //axis got a smaller msd than asked for):
      std::array<double,3> relativeMsd;
    };
    AxisSpectra
    splitSpectrumAmongAxes( const VDOSData&,
                            const UijShape& shape_of_tensor );

  }
}

#endif
