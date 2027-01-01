#ifndef NCrystal_CIFLoad_hh
#define NCrystal_CIFLoad_hh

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
#include "NCrystal/internal/sgsym/NCSGSymmetry.hh"
#include "NCrystal/internal/phys_utils/NCUijUtils.hh"
#include "NCrystal/internal/utils/NCAtomUtils.hh"

namespace NCRYSTAL_NAMESPACE {

  namespace CIF {

    /////////////////////////////////////////////////////////////////
    // Crystals as a minimal description from which NCMAT text can //
    // be written: cell, space group setting and atom roles with   //
    // their sites and displacements, plus metadata, notices and   //
    // warnings for comments.                                      //
    /////////////////////////////////////////////////////////////////

    //An atom role of the crystal (one NCMAT label), with its sites (one per
    //orbit of the space group):
    struct AtomRole final : private MoveOnly {
      struct Site final : private MoveOnly {
        Vector position;//fractional coordinates in [0,1)
        unsigned multiplicity = 0;//number of positions of the orbit
        Optional<UijUtils::Uij> uij;//Ustd
        VectS sourceLabels;//e.g. labels of CIF sites (for messages)
      };
      struct Displacement final {
        double uiso = 0.0;//Aa^2 (a.k.a. msd)
        Temperature temperature;//at which uiso was measured
      };
      AtomUtils::AtomComposition composition;//normalised
      double occupancy = 1.0;
      Optional<Displacement> displacement;
      std::vector<Site> sites;
    };

    //Metadata of the source as (key,value) pairs with unique keys. Known keys
    //are name (of the data, e.g. a file name), cod_id, mp_id, pub_title,
    //pub_authors, pub_journal, pub_year, pub_doi, cif_creation_method,
    //cif_creation_date and cif_authors:
    using SourceMetaData = SmallVector<std::pair<std::string,std::string>,8>;

    struct CrystalSpec final : private MoveOnly {
      SpaceGroup setting = SpaceGroup( SpaceGroupSettingIdx{ 1 } );//(P1)
      CellParameters cell;
      std::vector<AtomRole> roles;//in a fixed, reproducible order
      SourceMetaData sourceMetaData;
      std::string sourceFormula;//chemical formula given by the source, if any
      VectS notices;//e.g. the CIF field the uiso temperature was taken from
      VectS warnings;//from loading
    };

    ////////////////////////////////////////
    // Loading of crystals from CIF data. //
    ////////////////////////////////////////

    //Configuration of loadCrystal, usually made from cfg variables (cf.
    //CIFFactVars, which normalises and checks the values):
    struct CIFLoadCfg final : private MoveOnly {
      CIFPermissive permissive = CIFPermissive::NO;
      //Name of the data block with the crystal structure (without "data_"),
      //unless empty (cf. findUniqueStructProvItems):
      std::string block;
      //Use this space group setting instead of the one of the CIF data
      //(unless empty):
      std::string spacegroup;
      //Refine the structure with this registered structure refiner (unless
      //"none"), with the tolerances, permissive and quiet modes below:
      std::string refiner = "none";
      //Tolerances of positions (Aa), and of displacements and occupancies
      //(relative), for symmetry and equivalence checks:
      double tol_symprec = 0.01;
      double tol_uij = 1e-3;
      double tol_occu = 1e-3;
      static constexpr double tol_rel_max = 0.05;//(of tol_uij and tol_occu)
      //Do not give equivalent sites (same composition, occupancy and
      //displacements within the tolerances) a common atom role in NCMAT:
      bool nomerge = false;
      //Replace elements or isotopes (first) by compositions (second):
      std::vector<std::pair<std::string,AtomUtils::AtomComposition>> remap;
      //Temperature at which the uiso values were measured, which is otherwise
      //taken from the CIF data:
      Optional<Temperature> uisotemp;
      //For the NCMAT text (cf. writeNCMAT), not used by loadCrystal: the
      //Debye temperature of atom roles without displacements, and atom data
      //lines (e.g. "Si 28.09u 4.1491fm 0.004b 0.171b", one per label, sorted)
      //written first in the @ATOMDB section:
      Temperature fallbackdt = Temperature{ 300.0 };
      VectS atomdata;
      //Database id of the data source, e.g. "codid::9008460" or "mpid::87"
      //(or empty):
      std::string database_id;
      //No informative messages (e.g. from the structure refiner):
      bool quiet = false;
    };

    //The crystal of CIF data: read (cf. getAtoms), refined if requested,
    //grouped into atom roles, checked against the chemical formula of the CIF
    //data (proportions within the rounding errors of the formula plus 2%, a
    //warning if only matching without the occupancies), and remapped.
    //Warnings are added to the result, unless they are errors (BadInput) in
    //strict mode:
    CrystalSpec loadCrystal( const Document&, const CIFLoadCfg& );

    //Metadata of CIF data, as in CrystalSpec::sourceMetaData:
    SourceMetaData getSourceMetaData( const Document&, const StructProvItems&,
                                      StrView requestedDatabaseId,
                                      const CIFWarnFct& );

  }
}

#endif
