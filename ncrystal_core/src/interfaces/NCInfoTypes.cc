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

#include "NCrystal/interfaces/NCInfoTypes.hh"

namespace NC = NCrystal;

NC::HKLList::HKLList( HKLInfoType t )
  : m_type( t )
{
}

void NC::HKLList::addMemberStart( std::size_t nmembers_before )
{
  //Member indices are 32 bit, which limits the total number of members:
  if ( nmembers_before > std::numeric_limits<std::uint32_t>::max() )
    NCRYSTAL_THROW(CalcError,"Too many explicit HKL members in list.");
  m_mstart.push_back( static_cast<std::uint32_t>( nmembers_before ) );
}

void NC::HKLList::push_back( const HKLInfo& hi )
{
  if ( m_type == HKLInfoType::ExplicitHKLs
       || m_type == HKLInfoType::ExplicitNormals )
    NCRYSTAL_THROW(LogicError,"HKLList of this type needs explicit members.");
  m_fam.push_back( hi );
}

void NC::HKLList::push_back( const HKLInfo& hi, const HKL* members )
{
  if ( m_type != HKLInfoType::ExplicitHKLs )
    NCRYSTAL_THROW(LogicError,"HKLList of this type can not have explicit"
                   " HKL members.");
  addMemberStart( m_hkls.size() );
  for ( auto j : ncrange( hi.multiplicity / 2 ) )
    m_hkls.push_back( members[j] );
  m_fam.push_back( hi );
}

void NC::HKLList::push_back( const HKLInfo& hi,
                             const HKLInfo::Normal* members )
{
  if ( m_type != HKLInfoType::ExplicitNormals )
    NCRYSTAL_THROW(LogicError,"HKLList of this type can not have explicit"
                   " normals.");
  addMemberStart( m_normals.size() );
  for ( auto j : ncrange( hi.multiplicity / 2 ) )
    m_normals.push_back( members[j] );
  m_fam.push_back( hi );
}

void NC::HKLList::shrink_to_fit()
{
  m_fam.shrink_to_fit();
  m_hkls.shrink_to_fit();
  m_normals.shrink_to_fit();
  m_mstart.shrink_to_fit();
}

void NC::HKLList::clear() noexcept
{
  m_fam.clear();
  m_hkls.clear();
  m_normals.clear();
  m_mstart.clear();
}

void NC::HKLList::permuteFamilies( std::vector<std::uint32_t>& order )
{
  //Afterwards, family k is the old family order[k]. Members stay in place, so
  //only the families and their member start indices are permuted, following
  //the cycles of the permutation (marking visited positions in order):
  const std::size_t n = m_fam.size();
  nc_assert_always( order.size() == n );
  nc_assert_always( n <= std::numeric_limits<std::uint32_t>::max() );
  const bool hasmembers = m_mstart.size() > 0;
  nc_assert_always( !hasmembers || m_mstart.size() == n );
  for ( std::uint32_t k = 0; k < n; ++k ) {
    if ( order[k] == k )
      continue;
    const HKLInfo tmp = m_fam[k];
    const std::uint32_t tmp_ms = hasmembers ? m_mstart[k] : 0;
    std::uint32_t j = k;
    while ( true ) {
      const std::uint32_t src = order[j];
      order[j] = j;
      if ( src == k ) {
        m_fam[j] = tmp;
        if ( hasmembers )
          m_mstart[j] = tmp_ms;
        break;
      }
      m_fam[j] = m_fam[src];
      if ( hasmembers )
        m_mstart[j] = m_mstart[src];
      j = src;
    }
  }
}
