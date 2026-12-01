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

  struct RefinableStructure final : private MoveOnly {
    struct Atom {
      std::string label;//without whitespace
      unsigned composition_idx;
      double occupancy;
      Optional<double> uiso;
    };
    struct Position {
      unsigned atom_idx;//index into the atoms vector
      Vector xyz;
      Optional<std::array<double,6>> uij;//Ustd (U11,U22,U33,U12,U13,U23)
    };
    CellParameters cell;
    Optional<SpaceGroupSettingIdx> setting;
    std::vector<Atom> atoms;
    std::vector<Position> positions;
  };

  struct RefinementResult final : private MoveOnly {
    //The refined structure, in which the first position of each orbit is its
    //representative, uij is only given for positions where the refiner could
    //keep it (e.g. the representatives), and the atom labels are those of
    //their first source atoms:
    RefinableStructure structure;
    std::vector<std::vector<unsigned>> sourceAtoms;//per atom: the input atoms
    VectS warnings;
  };

  //Refines a structure with the given options. Must throw BadInput on
  //invalid input or failure:
  using StructureRefinerFct
    = std::function<RefinementResult( const RefinableStructure&,
                                      const std::string& options )>;

  //Register refiner under a name (an empty function removes it):
  void registerStructureRefiner( std::string name, StructureRefinerFct );
  Optional<StructureRefinerFct> getStructureRefiner( StrView name );

  //Like getStructureRefiner, but throws BadInput if not available:
  StructureRefinerFct getStructureRefinerOrThrow( StrView name );

  //Encoding of structures as flat arrays of numbers, used to pass them to and
  //from refiners in other languages:
  //
  //  [setting (0: none), a, b, c, alpha, beta, gamma,
  //   natoms, natoms x (composition_idx, occupancy, uiso),
  //   npos, npos x (atom_idx, x, y, z, u11, u22, u33, u12, u13, u23)]
  //
  //with NaN for missing uiso and uij values (all six for the latter). The
  //output of a refiner additionally has, for each of its atoms, the number of
  //source atoms followed by their indices. Labels are passed separately. The
  //decoding functions throw BadInput if the data is invalid:
  VectD encodeRefinableStructure( const RefinableStructure& );
  RefinableStructure decodeRefinableStructure( Span<const double>,
                                               const VectS& labels );
  RefinementResult decodeRefinementResult( Span<const double>,
                                           const RefinableStructure& input,
                                           VectS warnings );

}

#endif
