#ifndef NCrystal_AtomUtils_hh
#define NCrystal_AtomUtils_hh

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

#include "NCrystal/core/NCSmallVector.hh"
#include "NCrystal/internal/utils/NCMath.hh"
#include "NCrystal/internal/utils/NCStrView.hh"

namespace NCRYSTAL_NAMESPACE {
  namespace AtomUtils {

    /////////////////////////////
    // Z<->elementName mapping //
    /////////////////////////////

    //Returns empty string if invalid:
    const std::string& elementZToName(unsigned z);
    //Returns 0 if invalid:
    unsigned elementNameToZ(const std::string&);

    ////////////////////////////
    // Decode atomic symbols. //
    ////////////////////////////

    class AtomSymbol final {
    public:
      //Valid atomic symbols are:
      //
      //1) Elements: "H", "He", "Li", ...
      //2) Isotopes: "H1", "H2", "He3", "Li6", ... (impossible ones with A<Z are invalid)#
      //   NB: special aliases: "D" for "H2" and "T" for "H3".
      //3) Custom markers: "X", "X1", "X2", ..., "X9999" (and no others, and only
      //   up to "X99" before NCMAT v8).

      AtomSymbol(const std::string&);
      ~AtomSymbol() = default;

      bool isInvalid() const;
      bool isCustomMarker() const;
      bool isElement() const;
      bool isIsotope() const;

      //If isElement() or isIsotope() it is safe to call (NB: A() returns 0 for
      //elements):
      unsigned Z() const;
      unsigned A() const;

      //Name, with "D" and "T" for "H2" and "H3" (e.g. "Al", "B10", "D" or
      //"X5"), or an empty string if isInvalid():
      std::string prettyName() const;

      constexpr bool operator==( const AtomSymbol& ) const noexcept;
      constexpr bool operator<( const AtomSymbol& ) const noexcept;

    private:
      unsigned m_z = 0, m_a = 0;
      //(Z,0)=element, (Z,A>Z)=isotope, (0,1-10000)=custom("X{i-1}") (0,0)=invalid
      void longInit(const std::string&);
    };

    ////////////////////////////////////////////////////////////////////////////
    // Validate the syntax of atomdb lines.  This should be kept in sync with //
    // the NCMAT data spec in ncmat_doc.md and the cfg-str description in     //
    // NCMatCfg.hh. The special syntax available/required in cfg-strings      //
    // (with semicolons and @) is not handled here. In case of problems, a    //
    // BadInput exception is thrown, which means that any code implementing   //
    // subsequent parsing of the lines is allowed to simply assume correct    //
    // format. Note that it only validates a single line at a time, and       //
    // therefore does not verify that a line with the word "nodefaults" (v3   //
    // to v7) comes first. It also does not verify if a line is missing       //
    // previous definitions (i.e. if it refers to X5 it can't check if X5 was //
    // defined previously):                                                   //
    ////////////////////////////////////////////////////////////////////////////

    void validateAtomDBLine( const VectS& words,
                             unsigned ncmat_version
                             = supported_ncmat_format_version_max );

    ///////////////////////////////
    // Decode chemical formulas. //
    ///////////////////////////////

    //Helper function which can be used to decode chemical formulas like "He",
    //"SiO2", "Al2O3", etc. Will return a list of fractions and associated
    //decoded AtomSymbols. These symbols will always be valid elements (or
    //perhaps one day isotopes), never custom markers.
    //
    //This function only supports simple formulas like "Al2O3". In the future we
    //might add versions which would support fractions or isotopes.

    using DecodedChemForm = SmallVector_IC<std::pair<std::uint_least32_t,
                                                     AtomSymbol>,4>;
    DecodedChemForm decodeSimpleChemicalFormula( std::string );
    Optional<DecodedChemForm> tryDecodeSimpleChemicalFormula( std::string );
    void streamSimpleChemicalFormula( std::ostream&, const DecodedChemForm& );

    //General chemical formulas, like "Al2O3", "C60.5 H57 Cl", "Cu0.92 Zn0.08"
    //or "D2O": terms of an element (or D or T) and an optional count. Returns
    //the (count,symbol) terms in the given order, or NullOpt if the string is
    //not such a formula.
    using ChemFormTerms = std::vector<std::pair<double,AtomSymbol>>;
    Optional<ChemFormTerms> tryDecodeChemicalFormula( StrView );

    //As above, also giving the rounding error of each count (half a unit in its
    //last digit after the decimal point, zero for counts without one):
    Optional<ChemFormTerms> tryDecodeChemicalFormula( StrView,
                                                      VectD& roundingErrors );

    //Order entries in standard form (merge duplicates and sort by the Hill
    //System):
    DecodedChemForm normaliseSimpleChemicalFormula(const DecodedChemForm&);

    //Format a chemical formula like "Al2O3" from (name,count) pairs, with names
    //of elements or isotopes (e.g. "B10" or "D") and positive counts (at most
    //1e15). Merges duplicates (H2 and H3 as D and T) and orders by the Hill
    //system. Integral counts are divided by their greatest common divisor, and
    //non-integral counts are scaled to integers where that is shorter (e.g.
    //Al0.5O1.5 becomes AlO3). Isotopes are written in braces, like "{B10}",
    //except when there is a single entry, which is written as just its name:
    using NamedCounts = std::vector<std::pair<std::string,double>>;
    std::string formatChemicalFormula( NamedCounts );

    ////////////////////////
    // Scattering lengths //
    ////////////////////////

    //Optical theorem: |Im(b)| in sqrt(barn) per (cross section)*sqrt(ekin) in
    //barn*sqrt(eV):
    constexpr double const_xssqrte2imscatlen
    = 1e-4/(k4Pi*constexpr_sqrt(0.5*const_hhm));

    ////////////////////////////
    // Compositions of atoms. //
    ////////////////////////////

    //Natural elements or isotopes with fractions (e.g. 0.2 Al and 0.8 Cr).
    //Normalised compositions have names from AtomSymbol::prettyName(), no
    //duplicate names, fractions summing to 1, and entries sorted by decreasing
    //fraction (then name).

    struct AtomComposition final {
      SmallVector_IC<std::string,2> names;//e.g. "Al" or "B10"
      SmallVector_IC<double,2> fractions;//same length as names
      bool operator==( const AtomComposition& o ) const
      {
        return names == o.names && fractions == o.fractions;
      }
      bool operator!=( const AtomComposition& o ) const { return !(*this==o); }
    };

    //Normalised composition. Throws BadInput on invalid names or fractions
    //(each must be in (0,1], and their sum within 1e-5 of 1):
    AtomComposition normaliseAtomComposition( const AtomComposition& );
  }
}


////////////////////////////
// Inline implementations //
////////////////////////////

inline NCrystal::AtomUtils::AtomSymbol::AtomSymbol(const std::string& ss)
  : m_z(elementNameToZ(ss)),
    m_a(0)
{
  //Usual case of regular element names is inlined, other cases needs
  //longer init:
  if (m_z==0)
    longInit(ss);
}

inline constexpr bool NCrystal::AtomUtils::AtomSymbol::operator==( const AtomSymbol& o ) const noexcept
{
  return m_z == o.m_z && m_a == o.m_a;
}

inline constexpr bool NCrystal::AtomUtils::AtomSymbol::operator<( const AtomSymbol& o ) const noexcept
{
  return m_z == o.m_z ? (m_a < o.m_a) : ( m_z < o.m_z);
}

inline bool NCrystal::AtomUtils::AtomSymbol::isInvalid() const { return m_z == 0 && m_a ==0; }
inline bool NCrystal::AtomUtils::AtomSymbol::isCustomMarker() const { return m_z == 0 && m_a !=0; }
inline bool NCrystal::AtomUtils::AtomSymbol::isElement() const { return m_z != 0 && m_a ==0; }
inline bool NCrystal::AtomUtils::AtomSymbol::isIsotope() const { return m_z != 0 && m_a !=0; }
inline unsigned NCrystal::AtomUtils::AtomSymbol::Z() const { nc_assert(m_z != 0); return m_z; }
inline unsigned NCrystal::AtomUtils::AtomSymbol::A() const { nc_assert(m_z != 0); return m_a; }

#endif
