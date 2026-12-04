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

// Timing of the VDOS-to-kernel step alone (Gn expansion, grid and S filling,
// via DynInfoUtils::extractSABDataFromDynInfo without caching; no
// SABProcessor), for each VDOS-based element of each material. All caches
// are cleared before each material, so all get the same treatment. Before
// the timed repetitions of an element, one untimed call warms up caches
// shared by all materials (e.g. the FFT tables in NCFastConvolve.cc), so the
// timings only include work done for that one material. Prints
// min/median/max.
//
// Without arguments, a small fixed set is run as a plain pass/fail test
// (timings vary between runs, so there is no reference log). Usage:
//
//   sb_nctestapps_testperfvdos [nreps cfg1 [cfg2 ...]]

#include "NCrystal/factories/NCFactImpl.hh"
#include "NCrystal/factories/NCMatCfg.hh"
#include "NCrystal/interfaces/NCInfo.hh"
#include "NCrystal/internal/dyninfoutils/NCDynInfoUtils.hh"
#include "NCrystal/internal/utils/NCStrView.hh"
#include <chrono>
#include <cstdio>

namespace NC = NCrystal;

namespace {

  void benchMaterial( const std::string& cfgstr, unsigned nreps )
  {
    NC::clearCaches();
    NC::MatCfg matcfg( cfgstr );
    const NC::VDOS::VDOSLux vdoslux( matcfg.get_vdoslux() );
    auto info = NC::FactImpl::createInfo( cfgstr );
    for ( auto& di : info->getDynamicInfoList() ) {
      auto di_sk = dynamic_cast<const NC::DI_ScatKnl*>( di.get() );
      if ( !di_sk )
        continue;//not VDOS based (e.g. free gas, sterile)
      auto extract = [di_sk,&vdoslux]()
      {
        auto sab = NC::DynInfoUtils::extractSABDataFromDynInfo( di_sk, vdoslux,
                                                               false );
        nc_assert_always( sab != nullptr );
      };
      extract();//warm-up, untimed
      NC::VectD t;
      t.reserve( nreps );
      for ( unsigned i = 0; i < nreps; ++i ) {
        const auto t0 = std::chrono::steady_clock::now();
        extract();
        const auto t1 = std::chrono::steady_clock::now();
        t.push_back( std::chrono::duration<double,std::milli>(t1-t0).count() );
      }
      std::sort( t.begin(), t.end() );
      std::printf( "PERFVDOS: material=\"%s\" element=\"%s\" nreps=%u"
                   " min_ms=%.3f median_ms=%.3f max_ms=%.3f\n",
                   cfgstr.c_str(), di->atomData().elementName().c_str(),
                   nreps, t.front(), t.at(t.size()/2), t.back() );
    }
  }

}

int main( int argc, char** argv )
{
  //Unbuffered, so partial output survives a crash (redirected stdout is
  //fully buffered on Windows):
  std::setvbuf( stdout, nullptr, _IONBF, 0 );

  unsigned nreps = 5;
  std::vector<std::string> materials = { "Al_sg225.ncmat",
                                         "Li2O_sg225_LithiumOxide.ncmat" };
  if ( argc > 1 ) {
    auto opt_nreps = NC::StrView( argv[1] ).toUInt64();
    if ( argc < 3 || !opt_nreps.has_value() || opt_nreps.value() == 0
         || opt_nreps.value() > 1000000 ) {
      std::printf( "Usage: %s [nreps cfg1 [cfg2 ...]]\n", argv[0] );
      return 1;
    }
    nreps = static_cast<unsigned>( opt_nreps.value() );
    materials.assign( argv + 2, argv + argc );
  }
  for ( auto& cfgstr : materials )
    benchMaterial( cfgstr, nreps );
  return 0;
}
