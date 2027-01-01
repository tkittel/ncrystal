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

#include "NCrystal/internal/atomdb/NCAtomDBExtender.hh"
#include "NCrystal/internal/atomdb/NCAtomDB.hh"
#include "NCrystal/internal/atomdb/NCAtomDataBuilder.hh"
#include "NCrystal/internal/fact_utils/NCFactoryUtils.hh"
#include "NCrystal/internal/utils/NCString.hh"
#include "NCrystal/internal/utils/NCMath.hh"
#include "NCAtomCurvesDef.hh"

namespace NC = NCrystal;

namespace NCRYSTAL_NAMESPACE {
  namespace {
    //We group all entries in the global cache by their hash value. Whenever a
    //given AtomDBExtender instance populates the cache, it will check if it is
    //actually just replicating an AtomData instance which is already in the
    //cache. If so, it will populate it's own instance-specific cache with the
    //object from the global cache => same AtomData instance when e.g. loading
    //two different NCMAT files with the same new atom defined inside.
    static std::map<std::size_t,std::vector<AtomDataSP>> s_hash2atomdatas;
    static std::mutex s_hash2atomdatas_mutex;

    AtomDataSP cachedVersion( AtomDataSP ad )
    {
      NCRYSTAL_LOCK_GUARD(s_hash2atomdatas_mutex);
      static bool first = true;
      if (first) {
        first = false;
        registerCacheCleanupFunction( AtomDBExtender::clearGlobalCache );
      }
      auto & v = s_hash2atomdatas[ad->hash()];
      for (auto& existing_ad : v) {
        if ( ad->sameValuesAs(*existing_ad) )
          return existing_ad;
      }
      v.push_back(ad);
      return ad;
    }

    //The same atom, but without any energy dependency:
    AtomDataSP asConstant( const AtomDataSP& ad )
    {
      using AtomDataBuilder::buildAtomData;
      if ( ad->isComposite() ) {
        AtomDataBuilder::ComponentList components;
        components.reserve( ad->nComponents() );
        for ( auto i : ncrange( ad->nComponents() ) ) {
          const auto& c = ad->getComponent(i);
          components.push_back( { c.fraction, asConstant( c.data ) } );
        }
        return buildAtomData( std::move( components ) );
      }
      AtomDataBuilder::ElementBuilder b;
      b.Z = ad->Z();
      b.A = ad->isSingleIsotope() ? ad->A() : 0;
      b.mass = ad->averageMassAMU();
      b.coherentScatLen = { ad->coherentScatLenFM() };
      b.incoherentXS = ad->incoherentXS();
      b.captureXS = ad->captureXS();
      auto res = buildAtomData( std::move( b ) );
      return res->sameValuesAs( ad ) ? ad : res;
    }
  }
}

void NC::AtomDBExtender::addData( const std::string& line, unsigned format_version )
{
  std::string l(line);
  trim(l);
  if (l.empty())
    NCRYSTAL_THROW(BadInput,"Invalid AtomDB specification (empty line)");
  if (!isSimpleASCII(line,AllowTabs::No,AllowNewLine::No))
    NCRYSTAL_THROW2(BadInput,"Invalid AtomDB specification (must only contain simple ASCII characters) :\""<<line<<"\"");
  VectS words;
  split(words,l);
  addData(words,format_version);
}

void NC::AtomDBExtender::addData( const NC::VectS& words, unsigned format_version )
{
  if (format_version==0)
    format_version = 9999;
  if (format_version<3)
    format_version=3;//earliest NCMAT version with any support for custom atomdb

  //Extensive validation (after this we know we are in correct format, and we
  //won't get any "nodefaults" lines):
  AtomUtils::validateAtomDBLine( words, format_version );

  if ( words.back() == "constant" ) {
    //Applies to lines already added as well, so start over with those:
    if ( words.size() == 1 )
      m_allConstant = true;
    else
      m_constant.insert( AtomUtils::AtomSymbol( words.front() ) );
    m_db.clear();
    for ( auto& line : m_lines )
      applyLine( line );
    return;
  }
  applyLine( words );
  m_lines.push_back( words );
}

void NC::AtomDBExtender::applyLine( const VectS& words )
{
  nc_assert(words.size()<std::numeric_limits<unsigned>::max());
  const unsigned nwords = static_cast<unsigned>(words.size());
  nc_assert(nwords>=3);

  auto lookupWithErrorMsg = [this](const std::string& n) -> AtomDataSP
  {
    auto data = lookupAtomDataAllowMissing(n);
    if (!data)
      NCRYSTAL_THROW2(BadInput,"Invalid AtomDB specification (component \""
                      <<n<<"\" is not a known element, isotope, or mixture)");
    return data;
  };

  std::string label = words.at(0);

  if (words.at(1)=="is") {
    if (nwords==3 || nwords == 4) {
      //simply alias, "X is Al" or "X is 1.0 Al".
      nc_assert( nwords==3 || str2dbl(words.at(2))==1.0 );
      populateDB(label,lookupWithErrorMsg(words.back()));
      return;
    }
    //Proper mixture:
    unsigned ncomponents = (nwords - 2) / 2;
    nc_assert(ncomponents>=2);
    AtomDataBuilder::ComponentList components;
    components.reserve(ncomponents);
    StableSum totalfraction;
    for ( auto i : ncrange(ncomponents) ) {
      std::size_t ifirstword = 2+2*i;
      double fraction = -1.0;
      //important that next line is nc_assert_always, not just nc_assert!!!:
      nc_assert_always( safe_str2dbl(words.at(ifirstword),fraction) && !(fraction<=0) && !(fraction>1.0) );
      totalfraction.add(fraction);
      components.push_back( AtomData::Component{ fraction, lookupWithErrorMsg(words.at(ifirstword+1)) } );
    }
    //1e-9 here, 1e-10 in NCAtomUtils.cc (so safe to assert here):
    nc_assert(valueInInterval(1.0-1e-9,1.0+1e-9,totalfraction.sum()));
    double correction_factor = 1.0/totalfraction.sum();
    for (auto& c: components)
      c.fraction *= correction_factor;//"snap" to 1.0
    //Sort component list:
    std::stable_sort(components.begin(),components.end(),[](const AtomData::Component&a,const AtomData::Component&b)->bool
    {
      if (a.fraction!=b.fraction)
        return a.fraction>b.fraction;
      return *a.data < *b.data;
    });
    populateDB(label,AtomDataBuilder::buildAtomData(std::move(components)));
    return;
  } else {



    nc_assert(endswith(words.at(1),"u"));
    auto getDblWithUnit = []( const std::string& s,
                              const std::string& unit,
                              const char* value_name,
                              bool allow_zero,
                              bool allow_negative) -> double
    {
      if ( !endswith(s,unit) )
        NCRYSTAL_THROW2(BadInput,"Invalid syntax for "<<value_name<<" value in ATOMDB entry. Expected number prefixed with the unit \""<<unit<<"\" but got \""<<s<<"\"");
      auto valstr = s.substr(0,s.size()-unit.size());
      double value;
      if ( !safe_str2dbl( valstr, value ) || ncisnan(value) || ncisinf(value) )
        NCRYSTAL_THROW2(BadInput,"Invalid syntax for "<<value_name<<" value in ATOMDB entry. Expected finite number but got: \""<<valstr<<"\"");
      if ( !allow_zero && value == 0.0 )
        NCRYSTAL_THROW2(BadInput,"Invalid "<<value_name<<" value in ATOMDB entry. Number is not allowed to be zero.");
      if ( !allow_negative && !(value>=0.0) )
        NCRYSTAL_THROW2(BadInput,"Invalid "<<value_name<<" value in ATOMDB entry. Number is not allowed to be negative: \""<<s<<"\"");
      return value;
    };

    //Data entry:
    double mass = getDblWithUnit(words.at(1),"u"_s,"mass",false,false);
    AtomDataBuilder::ScatLenFM csl{ getDblWithUnit(words.at(2),"fm"_s,"coherent scattering length",true,true) };
    double incxs = getDblWithUnit(words.at(3),"b"_s,"incoherent cross section",true,false);
    double absxs = getDblWithUnit(words.at(4),"b"_s,"absorption cross section",true,false);
    nc_assert( !(mass<=0.0) );
    nc_assert( !(incxs<0.0) );
    nc_assert( !(absxs<0.0) );
    nc_assert( !ncisnan(mass) );
    AtomUtils::AtomSymbol sbl(label);
    if ( sbl.isInvalid()||sbl.isCustomMarker() )
      NCRYSTAL_THROW2(BadInput,"Invalid label in ATOMDB entry: \""<<label<<"\"");
    nc_assert(!sbl.isInvalid()&&!sbl.isCustomMarker());
    //Add entry for that element/isotope (note that label_trailingnumber is 0 if
    //we are not updating a specific isotope, which is as it should be for the
    //builder):
    AtomDataBuilder::ElementBuilder b;
    b.Z = sbl.Z();
    b.A = sbl.A();
    b.mass = AtomMass{DoValidate,mass};
    b.coherentScatLen = csl;
    b.incoherentXS = SigmaBound{DoValidate,incxs};
    b.captureXS = SigmaAbsorption{DoValidate,absxs};
    b.energyDependency = AtomCurves::createDefinitionData( b );
    populateDB(label,AtomDataBuilder::buildAtomData(std::move(b)));
    return;
  }
  nc_assert(false);//should not get here
}

NC::OptionalAtomDataSP NC::AtomDBExtender::lookupAtomDataAllowMissing(const std::string& lbl)
{
  auto it = m_db.find(lbl);
  if (it!=m_db.end())
    return it->second;
  if (m_allowInbuiltDB) {
    OptionalAtomDataSP ad = AtomDB::getIsotopeOrNatElem(lbl);
    if ( ad != nullptr )
      return ( isConstant( AtomUtils::AtomSymbol( lbl ) )
               ? OptionalAtomDataSP( cachedVersion( asConstant( ad ) ) ) : ad );
  }
  return nullptr;
}

NC::AtomDataSP NC::AtomDBExtender::lookupAtomData(const std::string& lbl)
{
  auto ad = lookupAtomDataAllowMissing(lbl);
  if ( ad == nullptr ) {
    AtomUtils::AtomSymbol atomsymbol(lbl);
    NCRYSTAL_THROW2(BadInput,"Atom with label \""<<lbl<<"\" is unknown"
                    <<((atomsymbol.isIsotope()&&m_allowInbuiltDB)
                       ?". If it is a valid isotope which is simply missing in NCrystal's"
                       " internal database you must define it yourself":"")
                    <<(m_allowInbuiltDB?".":" (note that access to the inbuilt"
                       " database was disabled)."));
  }
  return ad;
}

void NC::AtomDBExtender::clearGlobalCache()
{
  NCRYSTAL_LOCK_GUARD(s_hash2atomdatas_mutex);
  s_hash2atomdatas.clear();
}

bool NC::AtomDBExtender::isConstant( const AtomUtils::AtomSymbol& symbol ) const
{
  return m_allConstant || m_constant.count( symbol );
}

void NC::AtomDBExtender::populateDB(const std::string& lbl, NC::AtomDataSP ad)
{
  if ( isConstant( AtomUtils::AtomSymbol( lbl ) ) )
    ad = asConstant( ad );
  nc_map_force_emplace( m_db, lbl, cachedVersion( std::move( ad ) ) );
}
