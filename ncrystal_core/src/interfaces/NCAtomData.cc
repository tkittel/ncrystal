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

#include "NCrystal/interfaces/NCAtomData.hh"
#include "NCrystal/internal/utils/NCAtomUtils.hh"
#include "NCrystal/internal/utils/NCMath.hh"
#include <sstream>

namespace NC = NCrystal;

std::string NC::AtomData::elementName() const
{
  nc_assert(isElement());
  unsigned z = Z();
  std::string name = elementZToName(z);
  if (name.empty())
    NCRYSTAL_THROW2(BadInput,"Z-value ("<<z<<") of element is out of range");
  return name;
}

NC::SigmaBound NC::AtomData::coherentXS() const
{
  constexpr double kkk = k4Pi*0.01;//0.01 is barn/fm^2
  //Imaginary part of <b> in sqrt(barn):
  constexpr double kim = ( AtomUtils::const_xssqrte2imscatlen
                           *constexpr_sqrt( const_ekin_2200m_s.dbl() ) );
  return SigmaBound{ ncfma( m_csl*m_csl, kkk,
                            k4Pi*ncsquare( kim*m_axs ) ) };
}

std::string NC::AtomData::description(bool includeValues) const
{
  std::ostringstream ss;
  descriptionToStream(ss,includeValues);
  return ss.str();
}

void NC::AtomData::descriptionToStream(std::ostream& os, bool includeValues) const
{
  if ( isNaturalElement() ) {
    os<<elementName();//As guaranteed in NCAtomData.hh!!
  } else if ( isSingleIsotope() ) {
    os<<elementName()<<A();//As guaranteed in NCAtomData.hh!!
  } else {
    nc_assert(isComposite());
    if (isElement())
      os<<elementName();
    else
      os<<"Mix";
    os<<"{";
    unsigned nc = -m_classify;
    for ( unsigned i = 0; i < nc; ++i ) {
      os<< m_components[i].fraction*100.0<<"%";
      m_components[i].data->descriptionToStream(os,false);
      if (i+1!=nc)
        os<<"+";
    }
    os<<"}";
  }
  if (!includeValues)
    return;
  os<<"(cohSL="<<coherentScatLenFM()<<"fm"
    <<" cohXS="<<coherentXS()
    <<" incXS="<<incoherentXS()
    <<" absXS="<<captureXS()
    <<" mass="<<averageMassAMU();
  if (isElement())
    os<<" Z="<<Z();
  if (isSingleIsotope())
    os<<" A="<<A();
  os<<")";
}

bool NC::AtomData::operator<(const NC::AtomData & o) const
{
  //Z (multi-Z comes *after* elements)
  unsigned Zval = isElement() ? Z() : 999999;
  unsigned oZval = o.isElement() ? o.Z() : 999999;
  if ( Zval != oZval )
    return Zval < oZval;
  //cheap equality check before wasting more time below:
  if ( getUniqueID() == o.getUniqueID() )
    return false;
  //A (natural elements comes before isotopes):
  unsigned Aval = isSingleIsotope() ? A() : 0;
  unsigned oAval = o.isSingleIsotope() ? o.A() : 0;
  if ( Aval != oAval )
    return Aval < oAval;
  //Only get here rarely, hopefully.
  std::string descr = description();
  std::string odescr = o.description();
  if ( descr != odescr )
    return descr < odescr;
  return getUniqueID() < o.getUniqueID();
}

std::size_t NC::AtomData::hash() const
{
  static_assert(std::is_same<NC::HashValue,std::size_t>::value,"HashValue type changed");
  NC::HashValue tmp = calcHash(m_classify);
  hash_combine(tmp,m_z);
  hash_combine(tmp,m_m.dbl());
  hash_combine(tmp,m_ixs);
  hash_combine(tmp,m_csl);
  hash_combine(tmp,m_axs);
  hash_combine(tmp,m_energyDependencyDefinitionData!=nullptr);
  if (isComposite()) {
    unsigned nc = -m_classify;
    nc_assert_always(nc>0);
    for (unsigned i = 0; i < nc; ++i) {
      hash_combine(tmp,m_components[i].fraction);
      hash_combine(tmp,m_components[i].data->hash());
    }
  }
  return tmp;
}

const std::string& NC::AtomData::elementZToName(unsigned z)
{
  return ::NC::AtomUtils::elementZToName(z);
}

unsigned NC::AtomData::elementNameToZ(const std::string& name)
{
  return ::NC::AtomUtils::elementNameToZ(name);
}
