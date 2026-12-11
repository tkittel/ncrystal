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

  //Nested captures in one thread (the innermost one gets the warnings):
  s_npassedon = 0;
  using WC = NC::Msg::WarningCapture;
  WC outer( WC::Mode::Collect );
  NCRYSTAL_WARN("w1");
  {
    WC inner( WC::Mode::Spy );
    NCRYSTAL_WARN("w2");
    std::cout << "inner (spy) got " << inner.warnings().size()
              << " warning(s): " << inner.warnings().front() << std::endl;
  }
  NCRYSTAL_WARN("w3");
  std::cout << "outer (collect) got " << outer.warnings().size()
            << " warnings: " << outer.warnings().front() << ' '
            << outer.warnings().back() << std::endl;
  std::cout << "passed on: " << s_npassedon << std::endl;
  nc_assert_always( outer.warnings().size() == 2 );
  nc_assert_always( s_npassedon == 1 );
  return 0;
}
