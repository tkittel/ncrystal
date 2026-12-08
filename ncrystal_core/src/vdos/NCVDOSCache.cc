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

#include "NCrystal/internal/vdos/NCVDOSCache.hh"
#include "NCrystal/internal/vdos/NCVDOSEval.hh"
#include "NCrystal/internal/vdos/NCVDOSCfg.hh"
#include "NCrystal/internal/phys_utils/NCDebyeMSD.hh"
#include "NCrystal/internal/utils/NCMath.hh"
#include "NCrystal/internal/fact_utils/NCFactoryUtils.hh"
#include "NCrystal/internal/sab/NCSABFactory.hh"

namespace NC = NCrystal;

NC::VDOS::DI_VDOSShPtr::~DI_VDOSShPtr() = default;

namespace NCRYSTAL_NAMESPACE {
  namespace {
    static_assert( std::is_same<HashValue,std::size_t>::value, "" );
    HashValue vdosDataHash( const VDOSData& vd )
    {
      HashValue hash = calcHash( vd.elementMassAMU().dbl() );
      //Given the already ~0% clash probability and that our hash does not need
      //to be clash free, we don't hash the entire vd.vdos_density() vector.
      hash_combine(hash, vd.vdos_density().size() );
      hash_combine(hash, vd.vdos_density().front() );
      hash_combine(hash, vd.vdos_density().back() );
      hash_combine(hash, vd.vdos_egrid().first );
      hash_combine(hash, vd.vdos_egrid().second );
      hash_combine(hash, vd.temperature().dbl() );
      hash_combine(hash, vd.boundXS().dbl() );
      return hash;
    }

    struct VDOSCacheEntry {
      //Cache entry. In addition to the payload, we also keep track of when it
      //was last accessed. In case cache needs to be trimmed, this allows us to
      //remove those accessed furthest back in time first.
      VDOSCacheEntry(VDOS::VDOSDataHashPtr pl,  std::size_t la )
        : payload( std::move(pl) ), last_accessed(la) {}
      VDOS::VDOSDataHashPtr payload;
      std::size_t last_accessed = 0;
      //Default comparisons are on payload only
      bool operator<(const VDOSCacheEntry&o) const { return payload < o.payload; }
      bool operator<(const VDOS::VDOSDataHashPtr&o) const
      {
        return payload < o;
      }
    };
    struct VDOSCacheDB {
      std::mutex mtx;
      std::size_t call_count = 0;
      std::vector<VDOSCacheEntry> cache;//keep sorted
    };
    VDOSCacheDB& getVDOSCacheDB()
    {
      static VDOSCacheDB db;
      static const bool dummy = []()
      {
        registerCacheCleanupFunction([](){
          auto& db2 = getVDOSCacheDB();
          NCRYSTAL_LOCK_GUARD(db2.mtx);
          db2.cache.clear();
        });
        return false;
       }();
      (void) dummy;
      return db;
    }

  }
}

namespace NCRYSTAL_NAMESPACE {
  namespace {
    HashValue displacementShapesHash( const VDOS::DisplacementShapes& sh )
    {
      HashValue hash = calcHash( sh.entries().size() );
      for ( const auto& e : sh.entries() ) {
        hash_combine( hash, e.weight );
        for ( auto l : e.l )
          hash_combine( hash, l );
      }
      return hash;
    }
    bool identicalShapes( const VDOS::DisplacementShapes& a,
                          const VDOS::DisplacementShapes& b )
    {
      const auto ea = a.entries(), eb = b.entries();
      if ( ea.size() != eb.size() )
        return false;
      for ( std::size_t i = 0; i < ea.size(); ++i )
        if ( ea[i].weight != eb[i].weight || ea[i].l != eb[i].l )
          return false;
      return true;
    }
    struct ShapesCacheEntry {
      HashValue hash;
      std::shared_ptr<const VDOS::DisplacementShapesPtr::Holder> holder;
      std::size_t last_accessed;
    };
    struct ShapesCacheDB {
      std::mutex mtx;
      std::size_t call_count = 0;
      std::vector<ShapesCacheEntry> cache;
    };
    ShapesCacheDB& getShapesCacheDB()
    {
      static ShapesCacheDB db;
      static const bool dummy = []()
      {
        registerCacheCleanupFunction([](){
          auto& db2 = getShapesCacheDB();
          NCRYSTAL_LOCK_GUARD(db2.mtx);
          db2.cache.clear();
        });
        return false;
      }();
      (void) dummy;
      return db;
    }
  }
}

NC::VDOS::DisplacementShapesPtr
NC::VDOS::getCachedDisplacementShapes( DisplacementShapes&& shapes )
{
  const HashValue hash = displacementShapesHash( shapes );
  auto& db = getShapesCacheDB();
  NCRYSTAL_LOCK_GUARD(db.mtx);
  ++db.call_count;
  for ( auto& e : db.cache ) {
    if ( e.hash == hash && identicalShapes( e.holder->shapes, shapes ) ) {
      e.last_accessed = db.call_count;
      return DisplacementShapesPtr( e.holder );
    }
  }
  //Not found: add, first trimming the list to the 900 most recently used
  //entries if it would exceed 1000:
  if ( db.cache.size() + 1 > 1000 ) {
    std::sort( db.cache.begin(), db.cache.end(),
               []( const ShapesCacheEntry& a, const ShapesCacheEntry& b )
               { return a.last_accessed > b.last_accessed; } );
    db.cache.resize( 900 );
  }
  auto holder = std::make_shared<const DisplacementShapesPtr::Holder>
    ( DisplacementShapesPtr::Holder{ std::move( shapes ), UniqueID() } );
  db.cache.push_back( { hash, holder, db.call_count } );
  return DisplacementShapesPtr( std::move( holder ) );
}

NC::VDOS::VDOSDataHashPtr::VDOSDataHashPtr( shared_obj<const VDOSData> data )
  : m_data( std::move(data) ),
    m_hash( vdosDataHash(m_data) )
{
}

NC::VDOS::VDOSDataHashPtr NC::VDOS::getCachedVDOSDataHashPtr( VDOSData&& data )
{
  VDOSDataHashPtr newobj( makeSO<VDOSData>(std::move(data)) );

  //Check if object identical to newobj is already in cache:
  auto& db = getVDOSCacheDB();
  NCRYSTAL_LOCK_GUARD(db.mtx);

  ++db.call_count;

  auto it = std::lower_bound(db.cache.begin(), db.cache.end(), newobj);
  if (it != db.cache.end() && newobj == it->payload ) {
    //Already found! Note down access and return:
    it->last_accessed = db.call_count;
    newobj = it->payload;
    return newobj;
  }
  //Not found, so we must insert and sort cache. Potentially we might also trim
  //the cache if it grows too wildly. For simplicity: if it would exceed 1000 we
  //discard the 100 entries that were accessed longest ago. We could potentially
  //improve this by checking via a weakptr if any of those are still alive
  //somewhere before discarding them, but it seems a bit of a needless
  //complication.
  if ( db.cache.size()+1 > 1000 ) {
    //Trim it down to, say, 900. We do it by sorting on .last_accessed,
    //discarding entries. The final sort below will take care of putting
    //everything back in order.
    std::sort( db.cache.begin(), db.cache.end(),
               [](const VDOSCacheEntry& a, const VDOSCacheEntry& b)
               { return a.last_accessed > b.last_accessed; });
    while ( db.cache.size() > 900 )
      db.cache.pop_back();
  }
  db.cache.emplace_back( newobj, db.call_count );
  std::sort( db.cache.begin(), db.cache.end() );
  return newobj;
}

NC::VDOS::EnergyGridPtr::EnergyGridPtr( std::shared_ptr<const VectD> v )
{
  if ( !v || v->empty() ) {
    static const UniqueIDValue empty_uid = SAB::egridToUniqueID(nullptr);
    m_uid = empty_uid;
  } else {
    m_uid = SAB::egridToUniqueID(v);
    m_data = SAB::egridFromUniqueID(m_uid);
  }
}

NC::VDOS::EnergyGridPtr::EnergyGridPtr( const VectD& v )
{
  if ( v.empty() ) {
    static const UniqueIDValue empty_uid = SAB::egridToUniqueID(nullptr);
    m_uid = empty_uid;
  } else {
    m_uid = SAB::egridToUniqueID(v);
    m_data = SAB::egridFromUniqueID(m_uid);
  }
}

namespace NCRYSTAL_NAMESPACE {
  namespace VDOS {
    namespace {
      Optional<DisplacementShapesPtr>
      prepareShapes( Optional<DisplacementShapes> sh, VDOSLux vdoslux,
                     AtomMass mass, double t_over_tdebye, bool debye_model )
      {
        if ( sh.has_value() && vdoslux.allowIsotropicApproximation() )
          sh = snapNearlyIsotropicShapes
            ( sh.value(),
              calcIsotropyErrorFactor( mass, t_over_tdebye, debye_model ),
              createConfig( vdoslux ).aniso_isotropy_threshold );
        if ( !sh.has_value() )
          return NullOpt;
        return getCachedDisplacementShapes( std::move( sh.value() ) );
      }
    }
  }
}

NC::Optional<NC::VDOS::DisplacementShapesPtr>
NC::VDOS::prepareInelasticShapes( Optional<DisplacementShapes> sh,
                                  VDOSLux vdoslux, const VDOSData& vd )
{
  if ( !sh.has_value() )
    return NullOpt;
  if ( !vdoslux.allowIsotropicApproximation() )
    return getCachedDisplacementShapes( std::move( sh.value() ) );
  //T/TDebye with TDebye from the msd of the spectrum:
  const auto tdebye
    = debyeTempFromIsotropicMSD( VDOSEval( vd ).getMSD(), vd.temperature(),
                                 vd.elementMassAMU() );
  return prepareShapes( std::move( sh ), vdoslux, vd.elementMassAMU(),
                        vd.temperature().dbl() / tdebye.dbl(), false );
}

NC::Optional<NC::VDOS::DisplacementShapesPtr>
NC::VDOS::prepareInelasticShapes( Optional<DisplacementShapes> sh,
                                  VDOSLux vdoslux, DebyeTemperature tdebye,
                                  Temperature temp, AtomMass mass )
{
  return prepareShapes( std::move( sh ), vdoslux, mass,
                        temp.dbl() / tdebye.dbl(), true );
}
