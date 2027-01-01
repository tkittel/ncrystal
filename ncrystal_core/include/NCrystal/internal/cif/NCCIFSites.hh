#ifndef NCrystal_CIFSites_hh
#define NCrystal_CIFSites_hh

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
#include "NCrystal/internal/cif/NCCIFSetting.hh"
#include "NCrystal/internal/phys_utils/NCUijUtils.hh"
#include "NCrystal/internal/utils/NCAtomUtils.hh"

namespace NCRYSTAL_NAMESPACE {

  namespace CIF {

    //An atom of the crystal structure of CIF data: one or more sites (with
    //positive occupancy) at the same positions, merged into a composition:
    struct CIFAtom {
      std::vector<std::string> labels;//of the merged sites, in data order
      AtomUtils::AtomComposition composition;//normalised
      double occupancy;//total, at most 1
      //Isotropic displacement (Aa^2), and the anisotropic one (Ustd, at the
      //first position, rescaled to have uiso as Ueq), absent if not given:
      Optional<double> uiso;
      Optional<UijUtils::Uij> uij;
      std::vector<Vector> positions;//orbit, symmetrised site first
      std::vector<UijUtils::Uij> uijs;//at each position (empty without uij)
      //A split site (cf. expandSiteToOrbit): number of symmetry-equivalent
      //positions near each other (0 if not split) and their distance (Aa):
      unsigned splitPositions = 0;
      double splitDistance = 0.0;
    };

    //The atoms of the structure items (extracted from the Document), in the
    //given space group setting (cf. chooseSetting). Messages name the data
    //and the line of the site concerned:
    //  * Sites with occupancy 0 (or below) are skipped, and the element of a
    //    site is taken from its type symbol, or else from its label checked
    //    against the chemical formula (cf. elementFromCIFTypeSymbol and
    //    elementFromCIFLabel, with a warning). Occupancies above 1 by at
    //    most tolOccu, or by at most tolOccu plus 4 sigma (uncertainty and
    //    rounding error, but none for a plain "1") while at most 1.1, are
    //    taken as 1. Larger ones are BadInput, or taken as 1 with a warning up
    //    to 1.5 if permissive.
    //  * With expandOps (setting P 1), each site is first replaced by its
    //    distinct images (positions within 1e-4, cf. NCInfoBuilder), with
    //    their tensors transformed accordingly (after the Uiso checks below).
    //  * Sites are expanded into their orbits with lenient tolerances (cf.
    //    expandSiteToOrbit), with their tensors snapped to the site symmetry
    //    (BadInput if a component changes by more than 5% of the largest
    //    component plus twice its rounding error, or 1% plus 4 sigma if the
    //    tensor has uncertainties, using the largest for components without).
    //    The uiso of a site with a tensor is the Ueq of the tensor. A Uiso
    //    (or Biso) given as well is only checked: their difference
    //    relative to the larger may be up to 5% plus 4 sigma (uncertainties
    //    and rounding errors of the Uiso, the tensor and the cell, propagated
    //    in quadrature), up to 15% (30% if permissive) plus 4 sigma with a
    //    warning, and larger differences are BadInput.
    //    Tensors with all components zero are treated as absent.
    //  * Sites at the same positions are merged (their displacements must be
    //    identical, and their total occupancy is checked as above, with sigma
    //    in quadrature), and the total number of positions
    //    must agree with _atom_type_number_in_cell (1%) if given.
    //  * If the cell and the atoms have the symmetry of a setting with more
    //    operations in the same coordinates (within tolSymprec, in Aa, along
    //    each axis; 0 to disable), that setting is used (the highest order,
    //    the default setting among equal orders), with a warning, and atoms
    //    which become equivalent are merged (Uiso values and tensors must
    //    agree within tolUij, else BadInput, or the given setting is kept
    //    with a warning if permissive).
    //  * Split sites (cf. expandSiteToOrbit) are BadInput unless permissive
    //    (with a warning).
    //Isotropic and anisotropic displacements given as B are converted to U
    //(B = 8 pi^2 U, also for the rounding errors):
    struct CIFAtoms {
      SpaceGroup setting;//(the given one, or a higher symmetry)
      std::vector<CIFAtom> atoms;
    };
    CIFAtoms getAtoms( const Document&, const StructureItems&,
                       const CIFSetting&, CIFPermissive, double tolUij,
                       double tolOccu, double tolSymprec, const CIFWarnFct& );
  }
}

#endif
