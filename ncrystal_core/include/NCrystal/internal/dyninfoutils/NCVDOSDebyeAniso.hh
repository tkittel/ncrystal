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
    //spectrum of the entry is the average over the axes, from which kernels
    //are made as for other spectra with anisotropic displacements (see
    //NCVDOSDirSpectra.hh).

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

    //The averaged spectrum of the model (on a regular grid with 4000.5 bins
    //below the highest Debye energy, 4 times finer than in createVDOSDebye
    //since only the highest Debye energy can be centred in a bin):
    VDOSData createVDOSDebyeAxes( Span<const DebyeAxis>, Temperature,
                                  SigmaBound, AtomMass );

    //Effective temperature of the averaged spectrum:
    Temperature calcDebyeAxesEffectiveTemperature( Span<const DebyeAxis>,
                                                   Temperature );

    //Inelastic cross sections of the model per unit bound cross section,
    //without any phonon expansion: the one-phonon part of each axis (in the
    //order of createDebyeAxes) and the multi-phonon part, so that the cross
    //section of the entry is the sum of the former weighted by the axis
    //weights, plus the latter. The one-phonon part of each axis is that of
    //the model, with its Debye-Waller factor averaged over directions with a
    //3-point rule (dwTerms, as for VDOSDebyeXS with OnePhononOnly_t and the
    //Debye temperature of the entry as dwRef), while the multi-phonon part is
    //an approximation:
    //the direction average of that of isotropic Debye models with the msd of
    //each direction, plus a fitted correction where usesShapeCorrection (see
    //VDOSDebyeXS, whose supported ranges apply to all axes). Where the cross
    //section is above 1e-3 of the bound one, the sum agrees with phonon
    //expansions of the model within ~3e-3 for heavy atoms and ~4e-3 for
    //hydrogen at eigenvalue ratios up to 2. Stronger shapes are less
    //accurate: hydrogen at a ratio of 4 within 2e-2 at room temperature and
    //4e-2 when cold, carbon within 1.1e-2:
    struct VDOSDebyeAxesXS {
      std::vector<DebyeAxis> axes;
      std::vector<std::vector<PairDD>> dwTerms;//per axis
      std::vector<IsoXSTable> onePhonon;//per axis
      IsoXSTable multiPhonon;
      //The isotropic Debye models of the directions in multiPhonon (with
      //weights and multi-phonon cross sections), i.e. multiPhonon without
      //the fitted correction:
      struct MultiPhononModel {
        DebyeTemperature debyeTemperature;
        double weight;
        IsoXSTable xs;
      };
      std::vector<MultiPhononModel> multiPhononModels;
    };
    VDOSDebyeAxesXS createVDOSDebyeAxesXS( DebyeTemperature, Temperature,
                                           AtomMass,
                                           const VDOS::DisplacementShapes& );

    //Whether the correction (VDOSDebyeXS::ShapeCorrection_t) is used: where
    //it is certain to improve the cross section by more than 1e-3
    //(VDOSDebyeXS::calcShapeCorrectionGain), so not for nearly isotropic shapes
    //or where its fit is as uncertain as the correction is large:
    bool usesShapeCorrection( DebyeTemperature, Temperature, AtomMass,
                              const VDOS::DisplacementShapes& );
  }
}

#endif
