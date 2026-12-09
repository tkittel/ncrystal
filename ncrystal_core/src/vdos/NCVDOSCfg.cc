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

#include "NCrystal/internal/vdos/NCVDOSCfg.hh"
#include "NCrystal/internal/utils/NCString.hh"

namespace NC=NCrystal;

NC::VDOS::Cfg NC::VDOS::createConfig( VDOSLux vdoslux )
{
  constexpr double relcontriblvl[7]
    = { 1e-6, 1e-7, 1e-8, 1e-9, 1e-11, 1e-12, 1e-13 };
  constexpr std::uint64_t max_gn_npts[7]
    = { 1000000, 2000000, 3000000, 5000000, 10000000, 30000000, 100000000 };
  constexpr unsigned nalpha[7] = { 60, 110, 170, 280, 470, 770, 2000 };
  constexpr unsigned nbeta[7] = { 130, 240, 400, 650, 1080, 1770, 4000 };
  constexpr double rmax[7] = { 4.0, 3.0, 2.5, 2.0, 1.7, 1.5, 1.4 };
  const unsigned lvl = vdoslux.lvl();
  nc_assert_always( lvl <= 6 );
  Cfg cfg;
  cfg.relcontriblvl = relcontriblvl[lvl];
  cfg.max_gn_npts = max_gn_npts[lvl];
  cfg.grid_nalpha = nalpha[lvl];
  cfg.grid_nbeta = nbeta[lvl];
  cfg.grid_max_alpha_ratio = rmax[lvl];
  //Anisotropic displacement tensors: all sites are treated together at
  //levels 0 and 1 (at most 3 kernels per atom), and each site by itself
  //from level 2, with 3 points for triaxial sites at level 2 and 6 above,
  //except at level 6: 25 points at level 5 (each point of each site shape
  //costs one expansion; the 6 points have quadrature errors up to 0.5%).
  //FIXME: benchmark this on large, complex materials, and consider 16
  //points and/or level 4.
  if ( lvl >= 2 )
    cfg.aniso_npoints_triaxial = ( lvl == 2 ? 3 : ( lvl == 6 ? 25 : 6 ) );
  if ( lvl == 6 )
    cfg.aniso_triaxial_lvl = 5;
  constexpr double isothr[7] = { 0.1, 0.05, 5e-3, 1e-3, 5e-4, 1e-4, 5e-5 };
  cfg.aniso_isotropy_threshold = isothr[lvl];
  const unsigned override_nbins = ncgetenv_int("HACK_NBINS");
  if ( override_nbins )
    cfg.grid_nalpha = cfg.grid_nbeta = override_nbins;
  return cfg;
}
