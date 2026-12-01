#ifndef NCrystal_NCMATUtils_hh
#define NCrystal_NCMATUtils_hh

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

#include "NCrystal/internal/utils/NCAtomUtils.hh"

//NB: In the cif component as only CIF code uses them. Move them if needed
//elsewhere.

namespace NCRYSTAL_NAMESPACE {

  namespace NCMATUtils {

    //NB: The values in the next two lines must be kept in sync with
    //_default_number_format in ncrystal_python/src/NCrystal/_ncmatimpl.py:
    constexpr double defaultScalarRTol = 1e-13;
    constexpr double defaultVectorRTol = 1e-6;

    /////////////////////////////////////////////////////////////////////////
    // Parses an atom composition, like "Al", "0.2 Al 0.8 Cr" or "X is 0.2 //
    // Al 0.8 Cr" (giving also the name before "is"), and normalises it    //
    // (cf. normaliseAtomComposition). Throws BadInput on invalid syntax,  //
    // names or fractions:                                                 //
    /////////////////////////////////////////////////////////////////////////

    struct ParsedAtomComposition final : private MoveOnly {
      Optional<std::string> name;//the part before "is", if any
      AtomComposition composition;
    };

    ParsedAtomComposition parseAtomComposition( StrView );

    ////////////////////////////////////////////////////////////////////////////
    // Assigns NCMAT labels to the atom roles of a material (in the same      //
    // order), each role given by its composition as returned by              //
    // parseAtomComposition. A role which is a single element or isotope that //
    // no other role is gets that as its label, the others generic labels X1, //
    // X2, ... in input order, defined by the returned @ATOMDB lines          //
    // (fractions written with tolerance rtol):                               //
    ////////////////////////////////////////////////////////////////////////////

    struct LabelAssignment final : private MoveOnly {
      SmallVector<std::string,6> labels;//per atom role: e.g. "Al" or "X1"
      SmallVector<std::string,6> atomdbLines;//e.g. "X1 is 0.5 Al 0.5 Cu"
    };

    LabelAssignment assignLabels( Span<const AtomComposition>,
                                  double rtol = defaultScalarRTol );

    /////////////////////////////////////////////////////////////////////////
    // Computes the fractions of the elements of a material (as in         //
    // @DYNINFO) from the atom counts and site occupancies per atom role   //
    // (in the same order), with the texts for @ATOMOCCUPANCIES and        //
    // @DYNINFO (exact fractions with denominators up to 1000 where        //
    // possible, else numbers written with relative tolerance rtol):       //
    /////////////////////////////////////////////////////////////////////////

    struct ElementFraction final {
      std::string occupancyText;//as in @ATOMOCCUPANCIES (empty if 1)
      std::string fractionText;//as in @DYNINFO ("1/3", "1", or a number)
      double fraction;
    };

    SmallVector<ElementFraction,6>
    elementFractions( Span<const std::uint64_t> counts,
                      Span<const double> occupancies,
                      double rtol = defaultScalarRTol );

  }
}

#endif
