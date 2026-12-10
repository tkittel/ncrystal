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


// Query handles used concurrently from several threads: lookups of live
// handles racing with the creation, lookup and release of other handles
// (which keep rewriting the slots of the lookup cache in NCQueryImpl.cc).
// Threads are only used if available, via NCrystal's factory thread pool (so
// NCRYSTAL_DISABLE_THREADS is respected).

#include "NCrystal/internal/query/NCQuery.hh"
#include "NCrystal/internal/utils/NCString.hh"
#include "NCrystal/internal/fact_utils/NCFactoryJobs.hh"
#include "NCrystal/threads/NCFactThreads.hh"
#include <iostream>
#include <sstream>
#include <atomic>

namespace NC = NCrystal;

namespace {

  std::string query( const NC::Query& q )
  {
    std::ostringstream os;
    NC::JSONQuery( os, q );
    return os.str();
  }

  std::string store( const std::string& text )
  {
    //result is {"handle":"ID"}:
    auto r = query( { "test", "handlestore", "A", text } );
    return r.substr( 11, r.size() - 13 );
  }

  std::string get( const std::string& id )
  {
    auto r = query( { "test", "handleget", id } );
    return r.substr( 1, r.size() - 2 );
  }

  constexpr unsigned k_nthreads = 6;
  constexpr unsigned k_nloop = 4000;
  std::atomic<unsigned> s_nbad( 0 );
  std::atomic<unsigned> s_nlookups( 0 );

  void worker( unsigned t, unsigned nloop )
  {
    //Own long-lived handles, looked up in a loop while short-lived handles
    //are created, looked up and released:
    std::vector<std::pair<std::string,std::string>> own;
    for ( unsigned i = 0; i < 3; ++i ) {
      std::string text = "t" + std::to_string( t ) + "_" + std::to_string(i);
      own.emplace_back( store( text ), text );
    }
    unsigned nbad = 0;
    unsigned nlookups = 0;
    for ( unsigned i = 0; i < nloop; ++i ) {
      for ( auto& e : own ) {
        ++nlookups;
        if ( get( e.first ) != e.second )
          ++nbad;
      }
      if ( i % 4 == 0 ) {
        std::string text = "tmp" + std::to_string( t );
        auto id = store( text );
        ++nlookups;
        if ( get( id ) != text )
          ++nbad;
        query( { "handle", "release", id } );
      }
    }
    for ( auto& e : own )
      query( { "handle", "release", e.first } );
    s_nbad += nbad;
    s_nlookups += nlookups;
  }

  void expectError( const char * descr, const std::string& id )
  {
    try {
      get( id );
    } catch ( NC::Error::BadInput& e ) {
      std::cout << descr << ": BadInput: " << e.what() << std::endl;
      return;
    }
    nc_assert_always( false );
  }
}

int main()
{
  NC::FactoryThreadPool::enable( NC::ThreadCount{ k_nthreads } );
  {
    NC::FactoryJobs jobs;
    for ( unsigned t = 0; t < k_nthreads; ++t )
      jobs.queue( [t](){ worker( t, k_nloop ); } );
    jobs.waitAll();
  }
  NC::FactoryThreadPool::enable( NC::ThreadCount{ 0 } );
  std::cout << "jobs: " << k_nthreads << ", lookups: " << s_nlookups
            << ", wrong results: " << s_nbad << std::endl;
  nc_assert_always( s_nbad == 0 );
  nc_assert_always( query( { "handle", "count" } ) == "0" );

  //Released and unknown handles, and handles of other types:
  auto id = store( "abc" );
  std::cout << "lookup: " << get( id ) << std::endl;
  query( { "handle", "release", id } );
  expectError( "released", id );
  expectError( "unknown", "123456789" );
  auto r = query( { "test", "handlestore", "B" } );
  auto idb = r.substr( 11, r.size() - 13 );
  expectError( "other type", idb );
  query( { "handle", "release", idb } );
  std::cout << "handles in use: " << query( { "handle", "count" } )
            << std::endl;
  return 0;
}
