#ifndef NCrystal_StructRefiner_hh
#define NCrystal_StructRefiner_hh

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

#include "NCrystal/internal/sgsym/NCSGSymmetry.hh"
#include "NCrystal/internal/utils/NCSpan.hh"

////////////////////////////////////////////////////////////////////////////////
// Structure refinement functions, registered by name (e.g. "spglib", provided
// by the Python module). They may find a higher symmetry, change the cell and
// setting, adjust the positions, and merge atoms whose positions become
// symmetry equivalent. They are only used when requested by name, with an
// options string which only they interpret.
////////////////////////////////////////////////////////////////////////////////

namespace NCRYSTAL_NAMESPACE {

  //Input: all positions in the cell (refiners like spglib need them all):
  struct RefinableStructure final : private MoveOnly {
    struct Atom {
      std::string label;//non-empty, no whitespace (for messages)
      unsigned tag = 0;//atoms may only be merged if their tags are equal
      double occupancy = 1.0;
      Optional<double> uiso;
    };
    struct Position {
      unsigned atom_idx = 0;//index into the atoms vector
      Vector xyz = { 0.0, 0.0, 0.0 };
      Optional<std::array<double,6>> uij;//Ustd (U11,U22,U33,U12,U13,U23)
    };
    CellParameters cell;
    Optional<SpaceGroupSettingIdx> setting;
    std::vector<Atom> atoms;
    std::vector<Position> positions;
  };

  //Output: one site per orbit, in the refined cell and setting:
  struct RefinementResult final : private MoveOnly {
    struct Site {
      Vector position = { 0.0, 0.0, 0.0 };//representative of the orbit
      unsigned multiplicity = 0;//number of positions in the orbit
      Optional<std::array<double,6>> uij;//Ustd at position, if kept
      std::vector<unsigned> sourceAtoms;//input atoms, the first giving
                                        //composition, occupancy and uiso
    };
    SpaceGroupSettingIdx setting = SpaceGroupSettingIdx{1};
    CellParameters cell;
    std::vector<Site> sites;
    VectS warnings;
  };

  //Refines a structure with the given options. Must throw BadInput on
  //invalid input or failure:
  using StructureRefinerFct
    = std::function<RefinementResult( const RefinableStructure&,
                                      const std::string& options )>;

  //Register refiner under a name, replacing any existing one of that name (an
  //empty function removes it):
  void registerStructureRefiner( std::string name, StructureRefinerFct );
  Optional<StructureRefinerFct> getStructureRefiner( StrView name );

  //Refines the structure with the refiner "<name>" or "<name>:<options>",
  //checking input and output, including the multiplicities (throws BadInput
  //if invalid or if no such refiner is available):
  RefinementResult invokeStructureRefiner( StrView refiner,
                                           const RefinableStructure& );

  //Encodings as flat arrays of numbers, used to pass structures to and from
  //refiners in other languages, with uiso and uij encoded as 0 if absent:
  //
  //  input:  [setting (0: none), a, b, c, alpha, beta, gamma,
  //           natoms, natoms x (tag, occupancy, uiso),
  //           npos, npos x (atom_idx, x, y, z, u11, u22, u33, u12, u13, u23)]
  //  output: [setting, a, b, c, alpha, beta, gamma,
  //           nsites, nsites x (x, y, z, multiplicity,
  //                             u11, u22, u33, u12, u13, u23,
  //                             nsrc, nsrc x source atom index)]
  //
  //Labels are passed separately. Decoding throws BadInput if the data is
  //malformed:
  VectD encodeRefinableStructure( const RefinableStructure& );
  RefinableStructure decodeRefinableStructure( Span<const double>,
                                               const VectS& labels );
  RefinementResult decodeRefinementResult( Span<const double>,
                                           VectS warnings );

}

#endif
