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

#include "NCrystal/internal/absorb/NCAbsTabulated.hh"
#include "NCrystal/internal/utils/NCString.hh"

namespace NC = NCrystal;

NC::AbsTabulated::AbsTabulated( IsoXSTable t )
  : m_xs( std::move( t ) )
{
}

NC::CrossSect NC::AbsTabulated::crossSectionIsotropic( CachePtr&,
                                                       NeutronEnergy ekin ) const
{
  return CrossSect{ ekin.dbl() ? m_xs.eval( ekin.dbl() ) : kInfinity };
}

std::shared_ptr<NC::ProcImpl::Process>
NC::AbsTabulated::createMerged( const Process& other,
                                double scale_self,
                                double scale_other ) const
{
  const auto t = other.createIsoXSTable();
  if ( !t.has_value() )
    return nullptr;
  const std::pair<double,const IsoXSTable*> tables[2]
    = { { scale_self, &m_xs.table() }, { scale_other, &t.value() } };
  return std::make_shared<AbsTabulated>( mergeIsoXSTables( tables ) );
}

NC::Optional<NC::IsoXSTable> NC::AbsTabulated::createIsoXSTable() const
{
  return cloneIsoXSTable( m_xs.table() );
}

NC::Optional<std::string> NC::AbsTabulated::specificJSONDescription() const
{
  const auto npoints = m_xs.table().E.size();
  const SigmaAbsorption sigabs{ m_xs.eval( const_ekin_2200m_s.dbl() ) };
  std::ostringstream ss;
  {
    std::ostringstream tmp;
    tmp << "npoints=" << npoints << ";sigma_2200=" << sigabs;
    streamJSONDictEntry( ss, "summarystr", tmp.str(), JSONDictPos::FIRST );
  }
  streamJSONDictEntry( ss, "npoints", npoints );
  streamJSONDictEntry( ss, "sigma_abs", sigabs.dbl(), JSONDictPos::LAST );
  return ss.str();
}
