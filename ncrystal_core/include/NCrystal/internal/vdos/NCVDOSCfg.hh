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
      //(cf. rangeXNexpMX in NCVDOSAniso.hh). Must be in [1e-13,1e-5].
      double range_accuracy = 1e-13;

      //The remaining fields are only used for next-gen expansions (legacy
      //mode uses hardwired values):

      //Orders are added until the part of the last order above relcontriblvl
      //times its peak is outside the kinematic reach of the target Emax:
      double relcontriblvl = 1e-9;

      //Max total number of points in the Gn spectra (CPU and memory scale
      //with it):
      std::uint64_t max_gn_npts = 5000000;

      //Kernel grid dimensions, and the largest allowed ratio of neighbouring
      //alpha grid points (apart from the first two):
      unsigned grid_nalpha = 280;
      unsigned grid_nbeta = 650;
      double grid_max_alpha_ratio = 2.0;

      //In the S table, the weights of order n are zero outside its x-range
      //for fill_cut_factor*relcontriblvl (fill_cut_factor_g12 for orders 1
      //and 2, whose low-alpha tails dominate at the lowest energies):
      double fill_cut_factor = 1e-3;
      double fill_cut_factor_g12 = 1e-12;

      //For atoms with anisotropic displacement tensors: the number of
      //quadrature points (3, 6 or 25) for the powder average of each
      //triaxial site (model 2 of NCVDOSDirSpectra.hh). If not set, the
      //cheaper model 3 is used instead.
      Optional<unsigned> aniso_npoints_triaxial;

      //For atoms with a triaxial site: if set, the level of their kernels
      //(expansions and grids) instead of that of the vdoslux.
      Optional<unsigned> aniso_triaxial_lvl;

      //For atoms with anisotropic displacement tensors: the largest estimated
      //change of the inelastic cross section (see calcIsotropyErrorFactor in
      //NCVDOSAniso.hh) for which a tensor is taken as isotropic there.
      double aniso_isotropy_threshold = 1e-3;
    };

    Cfg createConfig( VDOSLux );

  }
}

#endif
