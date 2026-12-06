#ifndef NCrystal_VDOSDebyeAniso_hh
#define NCrystal_VDOSDebyeAniso_hh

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

#include "NCrystal/internal/vdos/NCVDOSAniso.hh"
#include "NCrystal/internal/utils/NCIsoXSUtils.hh"
#include "NCrystal/interfaces/NCSABData.hh"

namespace NCRYSTAL_NAMESPACE {

  namespace DynInfoUtils {

    //Model of a VDOSDebye entry with anisotropic displacements: vibrations
    //along each principal axis of the displacement tensor of each site follow
    //a Debye spectrum, with the Debye temperature giving the msd of that axis
    //(its eigenvalue of U/Ueq times the isotropic msd of the entry). The
    //spectrum of the entry is the average over the axes, and the
    //Debye-Waller factor depends on the direction as for other spectra (see
    //AlphaWeights in NCVDOSAniso.hh).

    //The axes of the model: weights (summing to 1), Debye temperatures
    //(ascending, equal ones merged) and relative msd values (eigenvalues of
    //U/Ueq), for an entry with the Debye temperature (i.e. isotropic msd) and
    //the shapes passed in:
    struct DebyeAxis {
      double weight;
      DebyeTemperature debyeTemperature;
      double relativeMsd;
    };
    std::vector<DebyeAxis>
    createDebyeAxes( DebyeTemperature, Temperature, AtomMass,
                     const VDOS::DisplacementShapes& );

    //The averaged spectrum of the model (on a regular grid with 1000.5 bins
    //below the highest Debye energy, cf. createVDOSDebye):
    VDOSData createVDOSDebyeAxes( Span<const DebyeAxis>, Temperature,
                                  SigmaBound, AtomMass );

    //Effective temperature of the averaged spectrum:
    Temperature calcDebyeAxesEffectiveTemperature( Span<const DebyeAxis>,
                                                   Temperature );

    //Inelastic cross sections of the model per unit bound cross section,
    //without any phonon expansion, as one table per axis (in the order of
    //createDebyeAxes): the cross section of the entry is their sum, weighted by
    //the axis weights. The one-phonon part of each axis is that of the model
    //(its Debye-Waller factor averaged over directions with a 3-point rule),
    //while the multi-phonon part (the same for all axes) is an approximation:
    //the direction average of that of isotropic Debye models with the msd of
    //each direction (see VDOSDebyeXS, whose supported ranges apply to all
    //axes). The sum agrees with phonon expansions of the model within ~2e-3
    //for heavy atoms at eigenvalue ratios of 2, a few percent for hydrogen
    //at such ratios or carbon at a ratio of 5, and 1e-1 for hydrogen at 4:
    std::vector<IsoXSTable>
    createVDOSDebyeAxesXSTables( DebyeTemperature, Temperature, AtomMass,
                                 const VDOS::DisplacementShapes& );
  }
}

#endif
