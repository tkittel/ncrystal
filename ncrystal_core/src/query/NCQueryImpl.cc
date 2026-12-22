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

#include "NCQueryImpl.hh"
#include "NCrystal/internal/utils/NCString.hh"
#include "NCrystal/interfaces/NCInfoTypes.hh"
#include "NCrystal/internal/vdos/NCVDOSEval.hh"
#include "NCrystal/internal/phys_utils/NCDebyeMSD.hh"

namespace NC = NCrystal;

NC::VectD NC::QueryImpl::decodeHexDoubles( StrView s )
{
  static_assert( std::numeric_limits<double>::is_iec559
                 && sizeof(double) == sizeof(std::uint64_t), "" );
  if ( s.size() % 16 != 0 )
    NCRYSTAL_THROW2(BadInput,"Invalid hex encoded doubles (length "
                    << s.size() << " is not a multiple of 16)");
  auto hexval = [&s]( char c ) -> std::uint64_t
  {
    if ( c >= '0' && c <= '9' )
      return static_cast<std::uint64_t>( c - '0' );
    if ( c >= 'a' && c <= 'f' )
      return static_cast<std::uint64_t>( c - 'a' + 10 );
    if ( c >= 'A' && c <= 'F' )
      return static_cast<std::uint64_t>( c - 'A' + 10 );
    NCRYSTAL_THROW2(BadInput,"Invalid character in hex encoded doubles: \""
                    << s << '"');
  };
  VectD res;
  res.reserve( s.size() / 16 );
  const char * c = s.data_begin();
  while ( c != s.data_begin() + s.size() ) {
    //Byte k (two hex digits) holds bits 8k..8k+7:
    std::uint64_t u = 0;
    for ( unsigned k = 0; k < 8; ++k, c += 2 )
      u |= ( ( hexval( c[0] ) << 4 ) | hexval( c[1] ) ) << ( 8 * k );
    double d;
    std::memcpy( &d, &u, sizeof(d) );
    res.push_back( d );
  }
  return res;
}

const char * NC::QueryImpl::dynInfoTypeName( const DynamicInfo& di )
{
  if ( dynamic_cast<const DI_Sterile*>(&di) )
    return "sterile";
  if ( dynamic_cast<const DI_FreeGas*>(&di) )
    return "freegas";
  if ( dynamic_cast<const DI_ScatKnlDirect*>(&di) )
    return "scatknl";
  if ( dynamic_cast<const DI_VDOS*>(&di) )
    return "vdos";
  if ( dynamic_cast<const DI_VDOSDebye*>(&di) )
    return "vdosdebye";
  return "other";
}

void NC::QueryImpl::streamKernelJSON( std::ostream& os, const SABData& sab,
                                      bool withSuggestedEmax,
                                      Optional<Temperature> teff,
                                      const VectD* egrid )
{
  os << "{\"alpha\":";
  streamJSONHugeDblVect( os, VectD( sab.alphaGrid() ) );
  os << ",\"beta\":";
  streamJSONHugeDblVect( os, VectD( sab.betaGrid() ) );
  os << ",\"sab\":";
  streamJSONHugeDblVect( os, VectD( sab.sab() ) );
  os << ",\"suggested_emax\":";
  if ( withSuggestedEmax )
    streamJSON( os, sab.suggestedEmax() );
  else
    os << "null";
  os << ",\"teff\":";
  if ( teff.has_value() )
    streamJSON( os, teff.value().dbl() );
  else
    os << "null";
  if ( egrid ) {
    os << ",\"egrid\":";
    streamJSONHugeDblVect( os, VectD( *egrid ) );
  }
  os << '}';
}

namespace NCRYSTAL_NAMESPACE {
  namespace QueryImpl {
    namespace {
      //Set once the handle table is destroyed at program exit (constant
      //initialised and never destroyed, so it can always be read). Threads
      //still using handles while the program exits are not supported:
      std::atomic<bool> s_handleDBGone( false );
      //Cache of the objects of recently used handles, so most lookups need
      //no lock. The slot of handle id is cache[id%kCacheSize]. Slots are
      //written under the mutex, as a seqlock: seq is odd while a write is in
      //progress, so a reader which sees the same even seq before and after
      //reading id and ptr got a consistent pair (seq never repeats, so this
      //also holds if a slot is rewritten with the same id meanwhile):
      constexpr std::uint64_t kCacheSize = 8;
      struct CacheSlot {
        std::atomic<std::uint64_t> seq{ 0 };
        std::atomic<std::uint64_t> id{ 0 };//0: empty
        std::atomic<const HandleBase*> ptr{ nullptr };
      };
      struct HandleDB {
        std::mutex mtx;
        std::map<std::uint64_t,shared_obj<const HandleBase>> objs;
        std::uint64_t lastid = 0;//last id handed out (0: none yet)
        CacheSlot cache[kCacheSize];
        ~HandleDB() { s_handleDBGone = true; }
      };
      //Must be called with the mutex locked:
      void setCacheSlot( HandleDB& db, std::uint64_t id, const HandleBase* p )
      {
        auto& s = db.cache[id % kCacheSize];
        s.seq.fetch_add( 1 );
        s.id.store( p ? id : 0 );
        s.ptr.store( p );
        s.seq.fetch_add( 1 );
      }
      //The handle table. Must not be called once s_handleDBGone is set (all
      //handles are then released already):
      HandleDB& getHandleDB()
      {
        static HandleDB db;
        return db;
      }
      std::uint64_t decodeHandleId( StrView id )
      {
        auto v = id.toUInt64();
        if ( !v.has_value() || v.value() == 0 )
          NCRYSTAL_THROW2(BadInput,"Invalid query handle \"" << id << '"');
        return v.value();
      }
      [[noreturn]] void unknownHandle( StrView id )
      {
        NCRYSTAL_THROW2(BadInput,"Invalid query handle \"" << id
                        << "\" (unknown or released)");
      }
    }
  }
}

std::string NC::QueryImpl::addHandle( shared_obj<const HandleBase> obj )
{
  if ( s_handleDBGone )
    NCRYSTAL_THROW( LogicError, "Query handles can not be added while the"
                    " program is exiting" );
  auto& db = getHandleDB();
  NCRYSTAL_LOCK_GUARD(db.mtx);
  const auto id = ++db.lastid;
  setCacheSlot( db, id, &*obj );
  db.objs.emplace( id, std::move( obj ) );
  return std::to_string( id );
}

const NC::QueryImpl::HandleBase& NC::QueryImpl::getHandleBase( StrView id )
{
  const auto i = decodeHandleId( id );
  if ( s_handleDBGone )
    unknownHandle( id );
  auto& db = getHandleDB();
  {
    auto& s = db.cache[i % kCacheSize];
    const auto seq = s.seq.load();
    if ( !( seq & 1 ) && s.id.load() == i ) {
      auto p = s.ptr.load();
      if ( s.seq.load() == seq ) {
        nc_assert( p != nullptr );
        return *p;
      }
    }
  }
  NCRYSTAL_LOCK_GUARD(db.mtx);
  auto it = db.objs.find( i );
  if ( it == db.objs.end() )
    unknownHandle( id );
  setCacheSlot( db, i, &*it->second );
  return *it->second;
}

void NC::QueryImpl::releaseHandle( StrView id )
{
  const auto i = decodeHandleId( id );
  if ( s_handleDBGone )
    return;//(e.g. objects of an application released after the table)
  //(any destruction of the object happens after unlocking):
  Optional<shared_obj<const HandleBase>> obj;
  {
    auto& db = getHandleDB();
    NCRYSTAL_LOCK_GUARD(db.mtx);
    auto it = db.objs.find( i );
    if ( it == db.objs.end() )
      unknownHandle( id );
    obj.emplace( std::move( it->second ) );
    db.objs.erase( it );
    if ( db.cache[i % kCacheSize].id.load() == i )
      setCacheSlot( db, i, nullptr );
  }
}

void NC::releaseQueryHandleNoThrow( StrView id ) noexcept
{
  assert( id.toUInt64().has_value() && id.toUInt64().value() > 0 );
  std::uint64_t i = 0;
  for ( char c : id )
    i = 10 * i + static_cast<std::uint64_t>( c - '0' );
  if ( QueryImpl::s_handleDBGone )
    return;//(e.g. objects of an application released after the table)
  //(any destruction of the object happens after unlocking):
  Optional<shared_obj<const QueryImpl::HandleBase>> obj;
  {
    auto& db = QueryImpl::getHandleDB();
    NCRYSTAL_LOCK_GUARD(db.mtx);
    auto it = db.objs.find( i );
    if ( it == db.objs.end() )
      return;//already released
    obj.emplace( std::move( it->second ) );
    db.objs.erase( it );
    if ( db.cache[i % QueryImpl::kCacheSize].id.load() == i )
      QueryImpl::setCacheSlot( db, i, nullptr );
  }
}

std::size_t NC::QueryImpl::handleCount()
{
  if ( s_handleDBGone )
    return 0;
  auto& db = getHandleDB();
  NCRYSTAL_LOCK_GUARD(db.mtx);
  return db.objs.size();
}

void NC::QueryImpl::streamVDOSAnalysisJSON( std::ostream& os,
                                            const VDOS::VDOSEval& ve )
{
  const double gamma0 = ve.calcGamma0();
  const double msd = ve.getMSD( gamma0 );
  const auto tdebye = debyeTempFromIsotropicMSD( msd, ve.temperature(),
                                                 ve.elementMassAMU() );
  streamJSONDictEntry( os, "msd", msd, JSONDictPos::FIRST );
  streamJSONDictEntry( os, "debye_temp", tdebye.dbl() );
  streamJSONDictEntry( os, "teff", ve.calcEffectiveTemperature() );
  streamJSONDictEntry( os, "cv", ve.calcHeatCapacity() );
  streamJSONDictEntry( os, "entropy", ve.calcEntropy() );
  streamJSONDictEntry( os, "gamma0", gamma0 );
  streamJSONDictEntry( os, "integral", ve.originalIntegral(),
                       JSONDictPos::LAST );
}
