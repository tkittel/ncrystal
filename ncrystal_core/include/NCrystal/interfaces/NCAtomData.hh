#ifndef NCrystal_AtomData_hh
#define NCrystal_AtomData_hh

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

#include "NCrystal/core/NCTypes.hh"

namespace NCRYSTAL_NAMESPACE {

  class AtomData;

  using AtomDataSP = shared_obj<const AtomData>;
  using OptionalAtomDataSP = std::shared_ptr<const AtomData>;

  class NCRYSTAL_API AtomData : public UniqueID, private NoCopyMove {
  public:

    //Immutable data structure providing physical constants related to a
    //particular mix of isotopes. This can be used to represent elements
    //(i.e. all isotopes having same Z) in either natural or enriched form, but
    //can also be used to represent atoms in doped crystals. E.g. if a small
    //fraction (0.1%) of Cr-ions replace some Al-ions in a Al2O3 lattice, the
    //AtomData could represent a mix of 0.1% Cr and 99.9% Al.

    //////////////////////////////
    //  Cross sections and mass //
    //////////////////////////////

    //Scattering lengths and bound cross sections at 2200m/s. Scattering lengths
    //are in sqrt(barn)=10fm, i.e. 10 times the unit of fm often used in the
    //field. The scattering length b is a complex number. Its imaginary part
    //follows from captureXS, and is only significant for strong absorbers like
    //Gd. In the following, <..> is the average over all constituents, isotopes
    //and spin states.

    AtomMass averageMassAMU() const;//in Daltons
    double coherentScatLen() const;//sqrt(barn), real part of <b>
    double coherentScatLenFM() const;//same in fm
    SigmaBound coherentXS() const;//barn, 4pi*|<b>|^2
    SigmaBound incoherentXS() const;//barn, 4pi*(<|b|^2>-|<b>|^2)
    SigmaBound scatteringXS() const;//barn, 4pi*<|b|^2> [=coherentXS()+incoherentXS()]
    SigmaAbsorption captureXS() const;//barn

    //Free rather than bound cross sections. The free cross sections are
    //obtained by multiplying the bound ones with (A/(1+A))^2 where A is the
    //mass relative to the neutron mass.
    SigmaFree freeScatteringXS() const;
    SigmaFree freeCoherentXS() const;
    SigmaFree freeIncoherentXS() const;

    //////////////////////////////////////
    //  Composition-related information //
    //////////////////////////////////////

    //Type (as boolean check or as enum):
    enum class AtomDataType { NatElem, SingleIsotope, Composite };
    AtomDataType getType() const;
    bool isNaturalElement() const;
    bool isSingleIsotope() const;
    bool isComposite() const;

    //A collection of atoms is considered an element, if all atoms share the same Z value:
    bool isElement() const;

    //Only call these after checking that isElement() is true:
    std::string elementName() const;
    unsigned Z() const;

    //Only call after checking that isSingleIsotope() is true:
    unsigned A() const;

    //Only call if isComposite() is true::
    struct NCRYSTAL_API Component {
      double fraction = -1.0;
      AtomDataSP data;
    };
    unsigned nComponents() const;
    const Component& getComponent(unsigned iComponent) const;

    ////////////////////////////////
    // Human-readable description //
    ////////////////////////////////

    //For human consumption only, do NOT use to determine values or behaviour of
    //algorithms!! The only guarantee is description(false) will return exactly
    //the element name for a natural element and a symbol like "H2" or "Al26"
    //for a single isotope (not aliases like "D" or "T"). However, in general
    //code should not rely on this!!:
    std::string description(bool includeValues=true) const;
    void descriptionToStream(std::ostream&,bool includeValues=true) const;

    //////////////////////////
    // Comparisons and hash //
    //////////////////////////

    bool operator <(const AtomData&) const;//Sorts roughly by (Z,A,description,uniqueid)
    bool operator ==(const AtomData& o) const
    {
      return !( *this < o ) && !( o < *this );
    }

    //Check if values, components (including their order) and energy dependency
    //are identical to those of another instance:
    bool sameValuesAs( const AtomData& ) const;

    //Hash value:
    std::size_t hash() const;

    /////////////////////////////
    // Z<->elementName mapping //
    /////////////////////////////

    static const std::string& elementZToName(unsigned);//returns empty string if invalid
    static unsigned elementNameToZ(const std::string&);//returns 0 if invalid

    ///////////////////////
    // Energy dependency //
    ///////////////////////

    //Scattering lengths and cross sections as functions of the neutron energy,
    //including resonances, at a given effective temperature of the atom. For
    //internal usage (cf. NCAtomCurves.hh).
    struct EnergyDependencyData;
    shared_obj<const EnergyDependencyData>
    createEnergyDependencyData( Temperature ) const;

    //////////////////////////////////////////////////////////
    // Users should not construct AtomData objects directly //
    //////////////////////////////////////////////////////////

    struct EnergyDependencyDefinitionData;
    struct InternalState;
    AtomData( InternalState&& );
    ~AtomData();

  private:
    AtomMass m_m;
    double m_ixs, m_csl, m_axs;
    Component * m_components = nullptr;
    int16_t m_classify;//>=1: 1 isotope with that A, 0: nat. elem., <0: composite with -m_classify parts.
    uint16_t m_z;//0 if not element
    std::shared_ptr<const EnergyDependencyDefinitionData> m_energyDependencyDefinitionData;
  };

  inline std::ostream& operator<< (std::ostream& os, const AtomData& data)
  {
    return data.descriptionToStream(os), os;
  }

}


////////////////////////////
// Inline implementations //
////////////////////////////

inline bool NCrystal::AtomData::isElement() const
{
  return m_z>0;
}

inline unsigned NCrystal::AtomData::Z() const
{
  nc_assert(isElement());
  return m_z;
}

inline unsigned NCrystal::AtomData::A() const
{
  nc_assert(isSingleIsotope());
  return m_classify;
}

inline NCrystal::AtomData::AtomDataType NCrystal::AtomData::getType() const
{
  if (isNaturalElement())
    return NCrystal::AtomData::AtomDataType::NatElem;
  return isComposite() ? NCrystal::AtomData::AtomDataType::Composite : NCrystal::AtomData::AtomDataType::SingleIsotope;
}

inline bool NCrystal::AtomData::isNaturalElement() const
{
  return m_classify==0;
}

inline bool NCrystal::AtomData::isSingleIsotope() const
{
  return m_classify>0;
}

inline bool NCrystal::AtomData::isComposite() const
{
  return m_classify<0;
}

inline NCrystal::AtomMass NCrystal::AtomData::averageMassAMU() const
{
  return m_m;
}

inline NCrystal::SigmaBound NCrystal::AtomData::incoherentXS() const
{
  return NCrystal::SigmaBound{m_ixs};
}

inline double NCrystal::AtomData::coherentScatLen() const
{
  return m_csl*0.1;//0.1 is sqrt(barn)/fm
}

inline double NCrystal::AtomData::coherentScatLenFM() const
{
  return m_csl;
}

inline NCrystal::SigmaBound NCrystal::AtomData::scatteringXS() const
{
  return NCrystal::SigmaBound{coherentXS().dbl()+m_ixs};
}

inline NCrystal::SigmaAbsorption NCrystal::AtomData::captureXS() const
{
  return SigmaAbsorption{ m_axs };
}
inline NCrystal::SigmaFree NCrystal::AtomData::freeScatteringXS() const
{
  return scatteringXS().free(m_m);
}

inline NCrystal::SigmaFree NCrystal::AtomData::freeCoherentXS() const
{
  return coherentXS().free(m_m);
}

inline NCrystal::SigmaFree NCrystal::AtomData::freeIncoherentXS() const
{
  return incoherentXS().free(m_m);
}

inline unsigned NCrystal::AtomData::nComponents() const
{
  return ( m_classify < 0 ? static_cast<unsigned>(-m_classify) : 0 );
}

inline const NCrystal::AtomData::Component& NCrystal::AtomData::getComponent(unsigned iComponent) const
{
  if ( ! ( m_classify < 0 && iComponent < static_cast<unsigned>(-m_classify) && m_components!=nullptr ) )
    NCRYSTAL_THROW(BadInput,"AtomData::getComponent invalid index requested (out of bounds)");
  return m_components[iComponent];
}
#endif
