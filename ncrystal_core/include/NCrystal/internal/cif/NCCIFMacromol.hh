#ifndef NCrystal_CIFMacromol_hh
#define NCrystal_CIFMacromol_hh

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

#include "NCrystal/internal/cif/NCCIFItems.hh"
#include "NCrystal/internal/utils/NCVector.hh"

namespace NCRYSTAL_NAMESPACE {

  namespace CIF {

    //The sites of macromolecular data (structure items with macromolecular,
    //extracted from the Document): labels like "A:DOD57:D1" (chain, residue
    //type and number with any insertion code, atom, and any alternative
    //location as a fourth part) and positions in fractional coordinates (not
    //wrapped), converted with the fractionalisation matrix and vector. The
    //data is checked (BadInput otherwise, in permissive mode too):
    //  * At most one model, and a matrix fitting the cell (lengths within
    //    0.5%, as some data has the matrix of a slightly different cell,
    //    angles within 0.1 degree, positive determinant).
    //  * No atoms are missing: no atoms with occupancy 0, waters (HOH, DOD)
    //    with two H or D, and the 20 standard amino acids with at least
    //    their number of H bound to carbon, plus one for the backbone N-H
    //    (except proline). H and D of the same name (H/D exchange) count
    //    once.
    //Warnings name the other residue types (not checked, except for single
    //atoms without H, i.e. ions), the missing bulk solvent, and ignored
    //anisotropic displacements:
    struct MacromolecularSites {
      std::vector<std::string> labels;
      std::vector<Vector> positions;
    };
    MacromolecularSites getMacromolecularSites( const Document&,
                                                const StructureItems&,
                                                const CIFWarnFct& );
  }
}

#endif
