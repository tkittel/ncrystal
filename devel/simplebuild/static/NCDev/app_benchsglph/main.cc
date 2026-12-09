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


#include "NCrystal/internal/vdos/NCVDOSDebyeSglPhSampler.hh"
#include "NCrystal/interfaces/NCRNG.hh"
#include <iostream>
#include <chrono>
#include <ctime>

namespace NC = NCrystal;

//Time per sample (thread CPU time, best of 3) of VDOSDebyeSglPhSampler for
//light and heavy atoms, cold and warm, with three Debye-Waller terms, for
//energies drawn log-uniformly in three ranges, and the construction time:

namespace {
  double cpuNs()
  {
    timespec ts;
    clock_gettime( CLOCK_THREAD_CPUTIME_ID, &ts );
    return ts.tv_sec * 1e9 + ts.tv_nsec;
  }
}

int main()
{
  struct Case { const char * name; double amu, td; };
  const std::vector<Case> cases = { { "H", 1.00794, 1200.0 },
                                    { "C", 12.011, 860.0 },
                                    { "Mg", 24.305, 300.0 },
                                    { "Pb", 207.2, 100.0 } };
  const std::vector<NC::PairDD> terms = { { 0.5, 0.6 }, { 0.3, 1.2 }, { 0.2, 2.0 } };
  auto rng = NC::createBuiltinRNG( 1 );
  volatile double sink = 0.0;
  for ( auto& c : cases ) {
    for ( double T : { 20.0, 293.0 } ) {
      const NC::DebyeTemperature td{ c.td };
      const double t0 = cpuNs();
      NC::VDOS::VDOSDebyeSglPhSampler s( td, NC::Temperature{ T },
                                         NC::AtomMass{ c.amu }, td, terms );
      std::cout << c.name << " T=" << T << "K: setup "
                << ( cpuNs() - t0 ) * 1e-3 << " us";
      for ( auto r : { NC::PairDD{ 1e-5, 1e-3 }, NC::PairDD{ 1e-3, 0.1 },
                       NC::PairDD{ 0.1, 1.0 } } ) {
        const unsigned long n = 300000;
        const double lr = std::log( r.second / r.first );
        double best = 1e300;
        for ( int rep = 0; rep < 3; ++rep ) {
          const double c0 = cpuNs();
          for ( unsigned long i = 0; i < n; ++i ) {
            const NC::NeutronEnergy ekin{ r.first * std::exp( rng->generate() * lr ) };
            sink = sink + s.sampleScatter( *rng, ekin ).ekin.dbl();
          }
          best = std::min( best, ( cpuNs() - c0 ) / n );
        }
        std::cout << ", E=[" << r.first << "," << r.second << "] eV: "
                  << static_cast<int>( best ) << " ns";
      }
      std::cout << std::endl;
    }
  }
  return sink > 1e300 ? 1 : 0;
}
