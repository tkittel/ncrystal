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

#include "NCrystal/internal/atomdb/NCAtomDataBuilder.hh"
#include "NCrystal/internal/utils/NCAtomUtils.hh"
#include "NCrystal/internal/utils/NCIter.hh"
#include "NCrystal/internal/utils/NCMath.hh"
#include "NCAtomCurvesDef.hh"

namespace NC = NCrystal;
namespace NCADB = NCrystal::AtomDataBuilder;

//NB: Only declared fully here, so only this file can construct AtomData
//objects!
struct NC::AtomData::InternalState {
  AtomMass mass;
  double incoherentXS, coherentScatLenFM, captureXS;
  AtomDataBuilder::ComponentList components;
  unsigned Z, A;//only for elements/isotopes
  std::shared_ptr<const EnergyDependencyDefinitionData> energyDependency;
};

namespace NCRYSTAL_NAMESPACE {
  namespace {
    using Component = AtomData::Component;
    //Ensure Components doesn't start to throw during operations below:
    static_assert(std::is_nothrow_destructible<Component>::value,"");
    static_assert(std::is_nothrow_move_constructible<Component>::value,"");

    Component * createComponents( AtomDataBuilder::ComponentList&& cl )
    {
      if ( cl.empty() )
        return nullptr;
      Component * res = AlignedAlloc::alignedAlloc<Component>( cl.size() );
      Component * it = res;
      for ( auto& c : cl )
        new ( it++ ) Component( std::move( c ) );
      return res;
    }

    void destroyComponents( Component * components, unsigned n )
    {
      for ( auto i : ncrange( n ) )
        components[i].~Component();
      AlignedAlloc::freeAlignedAlloc<Component>( components );
    }
  }
}

NC::AtomData::AtomData( InternalState&& state )
  : m_m( DoValidate, state.mass ),
    m_ixs( state.incoherentXS ),
    m_csl( state.coherentScatLenFM ),
    m_axs( state.captureXS ),
    m_classify( state.components.empty()
                ? static_cast<int>( state.A )
                : -static_cast<int>( state.components.size() ) ),
    m_z( state.Z ),
    m_energyDependencyDefinitionData( std::move( state.energyDependency ) )
{
  nc_assert_always( m_ixs >= 0.0 && m_axs >= 0.0 );
  if ( isElement() )
    elementName();//call to trigger range check on Z
  m_components = createComponents( std::move( state.components ) );
}

NC::AtomData::~AtomData()
{
  if ( m_components )
    destroyComponents( m_components, nComponents() );
}

NC::AtomDataSP NCADB::buildAtomData( ElementBuilder&& b )
{
  nc_assert_always( b.Z > 0 && ( b.A == 0 || b.A >= b.Z ) && b.A < 10000 );
  return makeSO<const AtomData>( AtomData::InternalState{
      b.mass, b.incoherentXS.dbl(), b.coherentScatLen.value,
      b.captureXS.dbl(), {}, b.Z, b.A, std::move( b.energyDependency ) } );
}

NC::AtomDataSP NCADB::buildAtomData( ComponentList&& components )
{
  nc_assert_always( components.size() >= 2 );
  nc_assert_always( components.size() < 32768 );

  StableSum sum_w, sum_wm, sum_wcsl, sum_waxs;
  const AtomData& first = components.front().data;
  bool sameZ = first.isElement();
  bool sameNuclide = !first.isComposite();
  for ( const auto& cf : components ) {
    const double w = cf.fraction;
    nc_assert_always( w>0.0 && w<=1.0 );
    const AtomData& c = cf.data;
    sum_w.add( w );
    sum_wm.add( w*c.averageMassAMU().dbl() );
    sum_wcsl.add( w*c.coherentScatLenFM() );
    sum_waxs.add( w*c.captureXS().dbl() );
    if ( sameZ && !( c.isElement() && c.Z() == first.Z() ) )
      sameZ = false;
    if ( sameNuclide && ( !sameZ || c.getType() != first.getType()
                          || ( c.isSingleIsotope() && c.A() != first.A() ) ) )
      sameNuclide = false;
  }
  if ( ncabs( sum_w.sum()-1.0 ) > 1e-9 )
    NCRYSTAL_THROW(BadInput,"Inconsistent atom data - component fractions do"
                   " not add up to 1.0");

  if ( sameNuclide ) {
    //All components are actually the same isotope or natural element.
    for ( const auto& cf : components )
      if ( !cf.data->sameValuesAs( first ) )
        NCRYSTAL_THROW(BadInput,"Composite atom data constructed from list of"
                       " supposedly identical parts -- but some values differ!");
    return components.front().data;
  }

  const double k = 1.0/sum_w.sum();//"snap" to unity.
  AtomData::InternalState state;
  state.Z = sameZ ? first.Z() : 0;
  state.A = 0;
  state.mass = AtomMass{ k*sum_wm.sum() };
  state.coherentScatLenFM = k*sum_wcsl.sum();
  state.captureXS = k*sum_waxs.sum();
  //The incoherent cross section also gets the variance of the (complex)
  //scattering length:
  constexpr double kim = ( AtomUtils::const_xssqrte2imscatlen
                           *constexpr_sqrt( const_ekin_2200m_s.dbl() ) );
  StableSum sum_wixs;
  for ( const auto& cf : components ) {
    const AtomData& c = cf.data;
    const double dre = 0.1*( c.coherentScatLenFM()-state.coherentScatLenFM );
    const double dim = kim*( c.captureXS().dbl()-state.captureXS );
    sum_wixs.add( cf.fraction*( c.incoherentXS().dbl()
                                + k4Pi*( dre*dre + dim*dim ) ) );
  }
  state.incoherentXS = k*sum_wixs.sum();
  state.components = std::move( components );
  return makeSO<const AtomData>( std::move( state ) );
}

bool NC::AtomData::sameValuesAs( const AtomData& o ) const
{
  if ( this == &o )
    return true;
  if ( m_classify != o.m_classify || m_z != o.m_z || m_m != o.m_m
       || m_ixs != o.m_ixs || m_csl != o.m_csl || m_axs != o.m_axs )
    return false;
  for ( auto i : ncrange( nComponents() ) )
    if ( m_components[i].fraction != o.m_components[i].fraction
         || !m_components[i].data->sameValuesAs( o.m_components[i].data ) )
      return false;
  const auto& def = m_energyDependencyDefinitionData;
  const auto& odef = o.m_energyDependencyDefinitionData;
  if ( !def || !odef )
    return !def && !odef;
  return AtomCurves::sameDefinitionData( *def, *odef );
}
