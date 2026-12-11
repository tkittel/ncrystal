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


// The ncrystal_query C function: items of any bytes, double arrays (right and
// wrong counts), huge arrays (also with "noexcept"), ncrystal_fill_jsonarray
// errors, and concurrent queries with and without huge arrays (via NCrystal's
// factory thread pool, so NCRYSTAL_DISABLE_THREADS is respected).

#include "NCrystal/ncrystal.h"
#include "NCrystal/internal/fact_utils/NCFactoryJobs.hh"
#include "NCrystal/threads/NCFactThreads.hh"
#include "NCrystal/internal/utils/NCStrView.hh"
#include <iostream>
#include <atomic>

namespace NC = NCrystal;

namespace {

  //Result of ncrystal_query, or "ERROR: <message>":
  std::string query( const std::vector<std::string>& items,
                     const std::vector<NC::VectD>& arrays = {},
                     unsigned flags = 0 )
  {
    std::vector<const char*> ip;
    std::vector<std::size_t> is;
    for ( auto& e : items ) {
      ip.push_back( e.data() );
      is.push_back( e.size() );
    }
    std::vector<const double*> ap;
    std::vector<std::size_t> as;
    for ( auto& a : arrays ) {
      ap.push_back( a.data() );
      as.push_back( a.size() );
    }
    char * raw = ncrystal_query( ip.data(), is.data(), ip.size(), ap.data(),
                                 as.data(), ap.size(), flags );
    if ( !raw ) {
      nc_assert_always( ncrystal_error() );
      std::string msg = std::string( "ERROR: " ) + ncrystal_lasterror();
      ncrystal_clearerror();
      return msg;
    }
    std::string res( raw );
    ncrystal_dealloc_string( raw );
    return res;
  }

  void show( const char * title, const std::string& res )
  {
    std::cout << title << ": " << res << std::endl;
  }

  //Key and size of the first huge-array placeholder in a result (key empty if
  //none):
  std::pair<std::string,std::size_t> firstPlaceholder( const std::string& s )
  {
    const std::string tag = "__ncrystal__dblarray::";
    auto i = s.find( tag );
    if ( i == std::string::npos )
      return { std::string(), 0 };
    i += tag.size();
    const auto j = s.find( "::", i );
    const auto k = s.find( '"', j );
    nc_assert_always( j != std::string::npos && k != std::string::npos );
    return { s.substr( i, j - i ), std::stoul( s.substr( j + 2, k - j - 2 ) ) };
  }

  //Retrieves a huge array (or "ERROR: <message>" as the only entry of the
  //second member):
  std::pair<NC::VectD,std::string> fill( const std::string& key,
                                         std::size_t n )
  {
    NC::VectD v( n, -1.0 );
    ncrystal_fill_jsonarray( key.c_str(), v.data() );
    if ( ncrystal_error() ) {
      std::string msg = std::string( "ERROR: " ) + ncrystal_lasterror();
      ncrystal_clearerror();
      return { NC::VectD(), msg };
    }
    return { v, std::string() };
  }

  //Values of a JSON list of numbers:
  NC::VectD parseList( const std::string& s )
  {
    nc_assert_always( s.size() >= 2 && s.front() == '[' && s.back() == ']' );
    NC::VectD res;
    for ( auto& e : NC::StrView( s ).substr( 1, s.size() - 2 ).split( ',' ) )
      res.push_back( e.toDbl().value() );
    return res;
  }

  std::string unquote( const std::string& s )
  {
    nc_assert_always( s.size() >= 2 && s.front() == '"' && s.back() == '"' );
    return s.substr( 1, s.size() - 2 );
  }

  //Cross sections with and without huge arrays (retrieving each and
  //comparing with the plain result), from several jobs at once:
  constexpr unsigned k_njobs = 8;
  constexpr unsigned k_nloop = 50;
  std::atomic<unsigned> s_nbad( 0 );
  void xsJob( const std::string& hs, const NC::VectD& ekin,
              const std::string& plain )
  {
    const auto expected = parseList( plain );
    for ( unsigned i = 0; i < k_nloop; ++i ) {
      if ( query( { "processhandle", hs, "xsect" }, { ekin } ) != plain )
        ++s_nbad;
      const auto r = query( { "processhandle", hs, "xsect" }, { ekin }, 0x1 );
      const auto p = firstPlaceholder( r );
      if ( fill( p.first, p.second ).first != expected )
        ++s_nbad;
    }
  }
}

int main()
{
  ncrystal_sethaltonerror( 0 );
  ncrystal_setquietonerror( 1 );

  //Items of any bytes, passed with their sizes:
  show( "texts", query( { "test", "inputtext", std::string( "a\x07z", 3 ),
                          "-dash", " -dash", "#;&<>", std::string( "", 0 ) } ) );
  //Double arrays:
  show( "arrays", query( { "test", "inputarray" },
                         { { 1.0, 2.0, 3.5 }, {}, { -1e300 } } ) );
  show( "no arrays", query( { "test", "inputarray" } ) );
  show( "arrays to non-array query",
        query( { "version" }, { { 1.0 } } ) );
  show( "wrong array count",
        query( { "vdos", "standardise", "append" }, { { 0.01, 0.02 } } ) );
  show( "noexcept with array error",
        query( { "noexcept", "version" }, { { 1.0 } } ) );

  //Huge arrays (flags 0x1), for cross sections of a process handle:
  const auto hm = unquote( query( { "createhandle", "matcfg",
                                    "Al_sg225.ncmat;temp=200K" } ) );
  const auto hs = unquote( query( { "createhandle", "scatter", hm } ) );
  NC::VectD ekin;
  for ( unsigned i = 0; i < 20; ++i )
    ekin.push_back( 0.001 * ( i + 1 ) );
  const auto plain = query( { "processhandle", hs, "xsect" }, { ekin } );
  const auto huge = query( { "processhandle", hs, "xsect" }, { ekin }, 0x1 );
  const auto p = firstPlaceholder( huge );
  std::cout << "plain result is a list: " << ( plain.front() == '[' )
            << ", huge result has placeholder of size " << p.second
            << std::endl;
  std::cout << "retrieved values same as plain result: "
            << ( fill( p.first, p.second ).first == parseList( plain ) )
            << std::endl;
  {
    auto msg = fill( p.first, p.second ).second;
    const auto i = msg.find( '"' + p.first + '"' );
    nc_assert_always( i != std::string::npos );
    show( "retrieved twice", msg.replace( i, p.first.size() + 2, "KEY" ) );
  }
  show( "unknown key", fill( "nosuchkey", 1 ).second );

  //"noexcept" results keep their placeholders:
  const auto hn = query( { "noexcept", "processhandle", hs, "xsect" },
                         { ekin }, 0x1 );
  const auto pn = firstPlaceholder( hn );
  std::cout << "noexcept result with placeholder: "
            << ( hn.rfind( "{\"result\":\"__ncrystal__dblarray::", 0 ) == 0 )
            << ", retrieved values same as plain result: "
            << ( fill( pn.first, pn.second ).first == parseList( plain ) )
            << std::endl;

  //Huge arrays of failing queries are discarded (the next key is one higher,
  //so the previous keys belong to the failing query), with or without
  //"noexcept", and also beyond the inline capacity of the key list:
  for ( auto n : { 1, 6 } ) {
    const auto ns = std::to_string( n );
    for ( bool ne : { false, true } ) {
      std::vector<std::string> q{ "test", "hugearrayerror", ns };
      if ( ne )
        q.insert( q.begin(), "noexcept" );
      const auto r = query( q, {}, 0x1 );
      const auto pnext = firstPlaceholder(
        query( { "processhandle", hs, "xsect" }, { ekin }, 0x1 ) );
      const auto knext = std::stoul( pnext.first );
      unsigned nleft = 0;
      for ( unsigned long k = knext - n; k < knext; ++k )
        nleft += fill( std::to_string( k ), 2 ).second.empty() ? 1 : 0;
      fill( pnext.first, pnext.second );
      std::cout << "failing query with " << n << " huge arrays"
                << ( ne ? " (noexcept)" : "" ) << ": " << r
                << ", arrays left: " << nleft << std::endl;
      nc_assert_always( nleft == 0 );
    }
  }

  //Concurrent queries:
  NC::FactoryThreadPool::enable( NC::ThreadCount{ k_njobs } );
  {
    NC::FactoryJobs jobs;
    for ( unsigned j = 0; j < k_njobs; ++j )
      jobs.queue( [&hs,&ekin,&plain](){ xsJob( hs, ekin, plain ); } );
    jobs.waitAll();
  }
  NC::FactoryThreadPool::enable( NC::ThreadCount{ 0 } );
  std::cout << "concurrent jobs: " << k_njobs << " x " << k_nloop
            << " x 2 queries, wrong results: " << s_nbad << std::endl;
  nc_assert_always( s_nbad == 0 );

  query( { "handle", "release", hs } );
  query( { "handle", "release", hm } );
  return 0;
}
