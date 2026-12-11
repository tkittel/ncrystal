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


// Warning captures (Msg::WarningCapture, used by ["noexcept",...]) in several
// threads at once: each must get exactly the warnings of its own thread, while
// warnings of threads without captures are passed on as usual. Threads are
// only used if available, via NCrystal's factory thread pool (so
// NCRYSTAL_DISABLE_THREADS is respected).

#include "NCrystal/internal/query/NCQuery.hh"
#include "NCrystal/ncrystal.h"
#include "NCrystal/internal/utils/NCMsg.hh"
#include "NCrystal/internal/utils/NCWarnRecord.hh"
#include "NCrystal/internal/fact_utils/NCFactoryJobs.hh"
#include "NCrystal/threads/NCFactThreads.hh"
#include <iostream>
#include <sstream>
#include <atomic>

namespace NC = NCrystal;

namespace {

  std::string query( const NC::Query& q )
  {
    //Via the C API, since only ncrystal_query supports "noexcept":
    std::vector<const char*> items;
    std::vector<std::size_t> sizes;
    for ( auto& e : q ) {
      items.push_back( e.data_begin() );
      sizes.push_back( e.size() );
    }
    char * raw = ncrystal_query( items.data(), sizes.data(), items.size(),
                                 nullptr, nullptr, 0, 0 );
    nc_assert_always( raw != nullptr );
    std::string res( raw );
    ncrystal_dealloc_string( raw );
    return res;
  }

  std::string joinWarnings( const NC::Msg::WarningCapture& wc )
  {
    std::string res;
    for ( auto& w : wc.warnings() )
      res += ( res.empty() ? "" : " " ) + w;
    return res;
  }

  constexpr unsigned k_nthreads = 6;
  constexpr unsigned k_nloop = 300;
  constexpr unsigned k_nplain = 2000;
  std::atomic<unsigned> s_npassedon( 0 );
  std::atomic<unsigned> s_nbad( 0 );

  void capturingThread( unsigned t, unsigned nloop )
  {
    for ( unsigned i = 0; i < nloop; ++i ) {
      const std::string w = "t" + std::to_string( t ) + "_" + std::to_string( i );
      auto r = query( { "noexcept", "warnings_collect", "test", "warning", w } );
      if ( r != "{\"result\":null,\"warnings\":[\"" + w + "\"]}" )
        ++s_nbad;
    }
  }

  void plainThread( unsigned nloop )
  {
    for ( unsigned i = 0; i < nloop; ++i )
      NCRYSTAL_WARN("plain warning");
  }
}

int main()
{
  NC::Msg::setMsgHandler( []( const char *, NC::MsgType mt )
                          {
                            if ( mt == NC::MsgType::Warning )
                              ++s_npassedon;
                          } );
  NC::FactoryThreadPool::enable( NC::ThreadCount{ k_nthreads + 1 } );
  {
    NC::FactoryJobs jobs;
    for ( unsigned t = 0; t < k_nthreads; ++t )
      jobs.queue( [t](){ capturingThread( t, k_nloop ); } );
    jobs.queue( [](){ plainThread( k_nplain ); } );
    jobs.waitAll();
  }
  NC::FactoryThreadPool::enable( NC::ThreadCount{ 0 } );
  std::cout << "jobs with captures: " << k_nthreads << " x " << k_nloop
            << ", wrong results: " << s_nbad << std::endl;
  std::cout << "warnings passed on from the job without captures: "
            << s_npassedon << " of " << k_nplain << std::endl;
  nc_assert_always( s_nbad == 0 );
  nc_assert_always( s_npassedon == k_nplain );

  //Nested captures in one thread (a spy passes the warnings on to the outer
  //capture, which does not print them):
  s_npassedon = 0;
  using WC = NC::Msg::WarningCapture;
  {
    WC outer( WC::Mode::Collect );
    NCRYSTAL_WARN("w1");
    {
      WC inner( WC::Mode::Spy );
      NCRYSTAL_WARN("w2");
      std::cout << "inner (spy) got: " << joinWarnings( inner ) << std::endl;
    }
    NCRYSTAL_WARN("w3");
    std::cout << "outer (collect) got: " << joinWarnings( outer )
              << ", passed on: " << s_npassedon << std::endl;
    nc_assert_always( outer.warnings().size() == 3 );
    nc_assert_always( s_npassedon == 0 );
  }

  //Records added silently (only to an innermost Build capture, not printed,
  //and not repeated in that capture), giving a record with warnings in
  //order and without repeats:
  {
    using NC::Msg::WarningRecord;
    auto mkrec = []( WarningRecord::Entries e )
    {
      return std::make_shared<const WarningRecord>( std::move( e ) );
    };
    WarningRecord::Entries ea;
    ea.emplace_back( std::string("s1") );
    ea.emplace_back( std::string("s2") );
    auto reca = mkrec( std::move( ea ) );
    WarningRecord::Entries eb;
    eb.emplace_back( std::string("s3") );
    eb.emplace_back( reca );
    auto recb = mkrec( std::move( eb ) );
    WarningRecord::Entries en;
    en.emplace_back( std::string("notbuild") );
    auto recn = mkrec( std::move( en ) );
    WC collect( WC::Mode::Collect );
    WC build( WC::Mode::Build );
    NCRYSTAL_WARN("s1");
    NC::Msg::addRecordSilently( reca );
    NC::Msg::addRecordSilently( recb );
    NC::Msg::addRecordSilently( reca );
    NC::Msg::addRecordSilently( nullptr );
    {
      WC spy( WC::Mode::Spy );
      NC::Msg::addRecordSilently( recn );
    }
    auto rec = build.record();
    nc_assert_always( rec != nullptr );
    std::cout << "record with silently added: ";
    for ( auto& w : rec->flatten() )
      std::cout << w << ' ';
    std::cout << "(" << rec->entries().size() << " entries)"
              << ", outer collect: " << joinWarnings( collect )
              << ", passed on: " << s_npassedon << std::endl;
    nc_assert_always( s_npassedon == 0 );
    WC empty( WC::Mode::Build );
    nc_assert_always( empty.record() == nullptr );
  }
  {
    using NC::Msg::WarningRecord;
    WarningRecord::Entries e;
    e.emplace_back( std::string("nobody") );
    //(no capture: nothing)
    NC::Msg::addRecordSilently( std::make_shared<const WarningRecord>( std::move( e ) ) );
  }
  nc_assert_always( s_npassedon == 0 );

  //Warnings of FactoryJobs jobs go to the captures of the queueing thread,
  //in queue order, independently of the number of threads:
  for ( unsigned nthreads : { 0u, 1u, 4u, 8u } ) {
    s_npassedon = 0;
    NC::FactoryThreadPool::enable( NC::ThreadCount{ nthreads } );
    WC outer( WC::Mode::Collect );
    {
      WC spy( WC::Mode::Spy );
      NCRYSTAL_WARN("before");
      NC::FactoryJobs jobs;
      for ( unsigned j = 0; j < 6; ++j ) {
        jobs.queue( [j]()
        {
          NCRYSTAL_WARN("job" << j << "a");
          if ( j == 3 ) {
            //Nested jobs:
            NC::FactoryJobs subjobs;
            for ( unsigned k = 0; k < 3; ++k )
              subjobs.queue( [k](){ NCRYSTAL_WARN("sub" << k); } );
            subjobs.waitAll();
          }
          NCRYSTAL_WARN("job" << j << "b");
        } );
        NCRYSTAL_WARN("queued" << j);
      }
      jobs.waitAll();
      NCRYSTAL_WARN("after");
      std::cout << "nthreads=" << nthreads << ": " << joinWarnings( spy )
                << std::endl;
    }
    nc_assert_always( s_npassedon == 0 );
  }
  NC::FactoryThreadPool::enable( NC::ThreadCount{ 0 } );
  return 0;
}
