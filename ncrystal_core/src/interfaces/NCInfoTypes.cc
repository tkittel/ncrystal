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

template<class T>
NC::HKLList::Blocks<T>::Blocks( Blocks&& o ) noexcept
{
  *this = std::move( o );
}

template<class T>
NC::HKLList::Blocks<T>&
NC::HKLList::Blocks<T>::operator=( Blocks&& o ) noexcept
{
  if ( this != &o ) {
    m_b = std::move( o.m_b );
    m_n = o.m_n;
    m_trimmed = o.m_trimmed;
    o.clear();
  }
  return *this;
}

template<class T>
void NC::HKLList::Blocks<T>::push_back( const T& t )
{
  static_assert( std::is_trivially_copyable<T>::value, "" );
  constexpr std::size_t kkk = mask + 1;//block size
  const std::size_t j = m_n & mask;
  if ( j == 0 ) {
    m_b.push_back( ncmake_unique_array<T>( kkk ) );
  } else if ( m_trimmed ) {
    auto full = ncmake_unique_array<T>( kkk );
    std::copy( m_b.back().get(), m_b.back().get() + j, full.get() );
    m_b.back() = std::move( full );
  }
  m_trimmed = false;
  m_b.back()[j] = t;
  ++m_n;
}

template<class T>
void NC::HKLList::Blocks<T>::truncate( std::size_t n )
{
  nc_assert_always( n <= m_n );
  const std::size_t nblocks = ( n + mask ) >> nbits;
  if ( m_b.size() > nblocks ) {
    //The new last block (if any) is a full one:
    while ( m_b.size() > nblocks )
      m_b.pop_back();
    m_trimmed = false;
  }
  m_n = n;
}

template<class T>
void NC::HKLList::Blocks<T>::shrink_to_fit()
{
  const std::size_t j = m_n & mask;
  if ( j == 0 || m_trimmed )
    return;
  auto exact = ncmake_unique_array<T>( j );
  std::copy( m_b.back().get(), m_b.back().get() + j, exact.get() );
  m_b.back() = std::move( exact );
  m_trimmed = true;
}

template<class T>
void NC::HKLList::Blocks<T>::clear() noexcept
{
  m_b.clear();
  m_n = 0;
  m_trimmed = false;
}

NC::HKLList::HKLList( HKLInfoType t )
  : m_type( t )
{
}

NC::HKLList::HKLList( HKLList&& ) noexcept = default;
NC::HKLList& NC::HKLList::operator=( HKLList&& ) noexcept = default;
NC::HKLList::~HKLList() = default;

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

void NC::HKLList::eraseFamilies( const std::vector<bool>& remove )
{
  //Families (and member start indices) are moved towards the front. So are
  //the members, if they are stored in family order (as after filling),
  //otherwise they are left in place:
  const std::size_t n = m_fam.size();
  nc_assert_always( remove.size() == n );
  const bool hasmembers = m_mstart.size() > 0;
  nc_assert_always( !hasmembers || m_mstart.size() == n );
  bool inorder = hasmembers;
  {
    std::size_t expected = 0;
    for ( std::size_t i = 0; inorder && i < n; ++i ) {
      inorder = ( m_mstart[i] == expected );
      expected += m_fam[i].multiplicity / 2;
    }
  }
  auto compact = [this,&remove,n,inorder]( auto& members )
  {
    std::size_t j = 0, mpos = 0;
    for ( std::size_t i = 0; i < n; ++i ) {
      if ( remove[i] )
        continue;
      if ( inorder ) {
        const std::size_t s = m_mstart[i];
        const std::size_t nm = m_fam[i].multiplicity / 2;
        for ( std::size_t k = 0; k < nm; ++k )
          members[mpos+k] = members[s+k];
        m_mstart[j] = static_cast<std::uint32_t>( mpos );
        mpos += nm;
      } else if ( m_mstart.size() ) {
        m_mstart[j] = m_mstart[i];
      }
      m_fam[j] = m_fam[i];
      ++j;
    }
    m_fam.truncate( j );
    if ( m_mstart.size() )
      m_mstart.truncate( j );
    if ( inorder )
      members.truncate( mpos );
  };
  if ( m_type == HKLInfoType::ExplicitNormals )
    compact( m_normals );
  else
    compact( m_hkls );
}
