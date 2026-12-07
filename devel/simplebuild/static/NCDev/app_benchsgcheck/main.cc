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

//Benchmark of the structure symmetry checks on the structures of NCMAT files
//(the calls made when loading them), for timing or profiling. Usage:
//
//   sb_ncdev_benchsgcheck NREPEAT FILE1.ncmat [FILE2.ncmat ...]

#include "NCrystal/factories/NCFactImpl.hh"
#include "NCrystal/internal/sgsym/NCSGSymmetry.hh"
#include "NCrystal/internal/sgsym/NCSpaceGroup.hh"
#include <chrono>
#include <cstdio>
#include <cstdlib>

namespace NC = NCrystal;

namespace {
  struct Item {
    std::string name;
    unsigned sgno;
    bool rhombo;
    NC::CellParameters cell;
    std::vector<std::vector<NC::Vector>> positions;
    NC::Optional<NC::SpaceGroup> best;//setting fitting the positions
  };
}

int main( int argc, char** argv )
{
  if ( argc < 3 )
    return 1;
  const int nrep = std::atoi( argv[1] );
  std::vector<Item> items;
  for ( int i = 2; i < argc; ++i ) {
    auto info = NC::FactImpl::createInfo( NC::MatCfg( std::string(argv[i])
                                                      + ";dcutoff=-1" ) );
    if ( !info->hasStructureInfo() || !info->hasAtomInfo() )
      continue;
    const auto& si = info->getStructureInfo();
    if ( !si.spacegroup )
      continue;
    Item it;
    it.name = argv[i];
    it.sgno = si.spacegroup;
    it.rhombo = NC::usesRhombohedralAxes( static_cast<int>( si.spacegroup ),
                                          si.alpha );
    it.cell = { si.lattice_a, si.lattice_b, si.lattice_c,
                si.alpha, si.beta, si.gamma };
    for ( auto& ai : info->getAtomInfos() ) {
      it.positions.emplace_back();
      for ( auto& p : ai.unitCellPositions() )
        it.positions.back().push_back( p.as<NC::Vector>() );
    }
    double bdev = NC::kInfinity;
    for ( auto& sg : NC::settingsCompatibleWithCell( it.sgno, it.cell ) ) {
      const double d = NC::checkStructureSymmetry( sg, it.positions )
        .maxDeviation;
      if ( d < bdev ) {
        bdev = d;
        it.best.emplace( sg );
      }
    }
    items.push_back( std::move( it ) );
  }
  std::printf( "%i structures\n", (int)items.size() );
  double dummy = 0.0;
  auto t0 = std::chrono::steady_clock::now();
  for ( int r = 0; r < nrep; ++r ) {
    for ( auto& it : items ) {
      //Candidates as in deduceSettingFromPositions (with a stricter bound):
      const auto cands = NC::settingsCompatibleWithCell( it.sgno, it.cell );
      for ( auto& sg : cands ) {
        dummy += NC::checkStructureSymmetry( sg, it.positions,
                                             1e-4 ).maxDeviation;
      }
      dummy += NC::checkStructureSymmetry( it.sgno, it.rhombo,
                                           it.positions ).maxDeviation;
    }
  }
  auto t1 = std::chrono::steady_clock::now();
  for ( int r = 0; r < nrep; ++r ) {
    for ( auto& it : items ) {
      if ( !it.best.has_value() )
        continue;
      const auto& sym = NC::SGSymmetry::get( it.best.value() );
      for ( auto& p : it.positions )
        dummy += NC::groupPositionsIntoOrbits( sym, it.cell, p, 1.0,
                                               NC::SGSiteTolerances::lenient()
                                               ).size();
    }
  }
  auto t2 = std::chrono::steady_clock::now();
  std::printf( "checkStructureSymmetry: %.4f s\n",
               std::chrono::duration<double>( t1 - t0 ).count() );
  std::printf( "groupPositionsIntoOrbits: %.4f s\n",
               std::chrono::duration<double>( t2 - t1 ).count() );
  std::printf( "(dummy %g)\n", dummy );
  return 0;
}
