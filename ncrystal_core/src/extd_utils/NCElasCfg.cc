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

#include "NCrystal/internal/extd_utils/NCElasCfg.hh"

namespace NC = NCrystal;

NC::ElasCfg::Cfg NC::ElasCfg::createConfig( int elaslux )
{
  constexpr double dcutoff_min[7]
    = { 0.3, 0.2, 0.15, 0.1, 0.08, 0.065, 0.05 };
  constexpr double max_omitted_fraction[7]
    = { 1e-1, 3e-2, 1e-2, 1e-3, 1e-4, 1e-5, 1e-6 };
  constexpr double soft_seconds[7] = { 0.01, 0.03, 0.06, 0.1, 0.5, 2.5, 15.0 };
  constexpr double soft_bytes[7] = { 5e6, 10e6, 20e6, 50e6, 200e6, 500e6, 2e9 };
  constexpr double hard_seconds[7] = { 0.03, 0.06, 0.1, 0.5, 2.5, 15.0, 60.0 };
  constexpr double hard_bytes[7] = { 10e6, 20e6, 50e6, 200e6, 500e6, 1e9, 2e9 };
  nc_assert_always( elaslux >= 0 && elaslux <= 6 );
  const auto i = static_cast<std::size_t>( elaslux );
  Cfg cfg;
  cfg.dcutoff_min = dcutoff_min[i];
  cfg.max_omitted_fraction = max_omitted_fraction[i];
  cfg.soft_seconds = soft_seconds[i];
  cfg.soft_bytes = soft_bytes[i];
  cfg.hard_seconds = hard_seconds[i];
  cfg.hard_bytes = hard_bytes[i];
  //A fixed share of the allowed omitted fraction (the automatic dcutoff aims
  //at the rest):
  cfg.fsqcut_fraction = 0.2 * cfg.max_omitted_fraction;
  return cfg;
}
