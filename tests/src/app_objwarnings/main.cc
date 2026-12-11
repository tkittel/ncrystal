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


// Warnings of factory results (FactImpl::warnings): the same when taken from
// a cache, including those of the objects they are made from, independent of
// the number of threads, and kept with the result rather than the object (an
// object reused by a factory which warns has that warning only there).

#include "NCrystal/factories/NCFactImpl.hh"
#include "NCrystal/factories/NCDataSources.hh"
#include "NCrystal/interfaces/NCInfo.hh"
#include "NCrystal/interfaces/NCProcImpl.hh"
#include "NCrystal/internal/utils/NCMsg.hh"
#include "NCrystal/threads/NCFactThreads.hh"
#include <iostream>

namespace NC = NCrystal;
namespace NCF = NCrystal::FactImpl;

namespace {

  unsigned s_nprinted = 0;

  //Al with one atom slightly off its symmetric position (dev), which gives a
  //warning when loaded:
  std::string ncmat( const char * dev )
  {
    return std::string( "NCMAT v7\n@CELL\n  cubic 4.05\n@SPACEGROUP\n  225\n"
                        "@ATOMPOSITIONS\n  Al 0 0 0\n  Al 0 0.5 0.5\n"
                        "  Al 0.5 0 0.5\n  Al 0.5 0.5 " ) + dev
      + "\n@DEBYETEMPERATURE\n  Al 410\n";
  }

  //Shortened warnings (the deviation stated, which identifies them):
  std::string brief( const NC::VectS& w )
  {
    std::string res = "[";
    for ( auto& e : w ) {
      auto i = e.find( "deviation of a symmetry image" );
      res += ( res.size() > 1 ? " | " : "" )
        + ( i == std::string::npos ? e
            : "deviation " + e.substr( e.find( ": ", i ) + 2, 5 ) );
    }
    return res + "]";
  }

  void show( const char * title, const NC::VectS& w )
  {
    std::cout << title << ": " << brief( w ) << " (printed so far: "
              << s_nprinted << ")" << std::endl;
  }

  //Scatter factory used only on explicit request, which warns and returns
  //the standard process of warnB.ncmat unchanged:
  class WarnScatFactory final : public NCF::ScatterFactory {
  public:
    const char * name() const noexcept override { return "warnscatfact"; }
    Priority query( const NCF::ScatterRequest& ) const override
    {
      return Priority::OnlyOnExplicitRequest;
    }
    NC::ProcImpl::ProcPtr produce( const NCF::ScatterRequest& ) const override
    {
      NCRYSTAL_WARN("warnscatfact warning");
      return NCF::createScatter( NC::MatCfg( "warnB.ncmat" ) );
    }
  };
}

int main()
{
  NC::Msg::setMsgHandler( []( const char *, NC::MsgType mt )
                          {
                            if ( mt == NC::MsgType::Warning )
                              ++s_nprinted;
                          } );
  NC::DataSources::registerInMemoryFileData( "warnA.ncmat", ncmat( "0.001" ) );
  NC::DataSources::registerInMemoryFileData( "warnB.ncmat", ncmat( "0.002" ) );
  NCF::registerFactory( NC::ncmake_unique<WarnScatFactory>() );

  //Info objects, new and from the cache (printed only once):
  auto infoA = NCF::createInfo( NC::MatCfg( "warnA.ncmat" ) );
  show( "info A", NCF::warnings( infoA ) );
  auto infoA2 = NCF::createInfo( NC::MatCfg( "warnA.ncmat" ) );
  show( "info A again (cached)", NCF::warnings( infoA2 ) );
  nc_assert_always( NCF::warnings( infoA2 ) == NCF::warnings( infoA ) );

  //Density override layer (with the underlying object's warnings):
  auto infoAd = NCF::createInfo( NC::MatCfg( "warnA.ncmat;density=2gcm3" ) );
  show( "info A with density override", NCF::warnings( infoAd ) );

  //Processes get the warnings of their Info objects:
  auto scA = NCF::createScatter( NC::MatCfg( "warnA.ncmat" ) );
  show( "scatter A", NCF::warnings( scA ) );
  auto absA = NCF::createAbsorption( NC::MatCfg( "warnA.ncmat" ) );
  show( "absorption A", NCF::warnings( absA ) );

  //Objects without warnings:
  show( "info Al_sg225", NCF::warnings( NCF::createInfo( NC::MatCfg( "Al_sg225.ncmat" ) ) ) );

  //Multiphase (phases made in parallel when threads are enabled), with
  //caches cleared each time:
  NC::VectS mpref;
  for ( unsigned nthreads : { 0u, 4u } ) {
    NC::clearCaches();
    NC::FactoryThreadPool::enable( NC::ThreadCount{ nthreads } );
    auto mp = NCF::createInfo(
      NC::MatCfg( "phases<0.5*warnA.ncmat&0.5*warnB.ncmat>" ) );
    auto mpsc = NCF::createScatter(
      NC::MatCfg( "phases<0.5*warnA.ncmat&0.5*warnB.ncmat>" ) );
    std::cout << "nthreads=" << nthreads << ": ";
    show( "multiphase info", NCF::warnings( mp ) );
    std::cout << "nthreads=" << nthreads << ": ";
    show( "multiphase scatter", NCF::warnings( mpsc ) );
    if ( mpref.empty() )
      mpref = NCF::warnings( mp );
    nc_assert_always( NCF::warnings( mp ) == mpref );
    nc_assert_always( NCF::warnings( mpsc ) == mpref );
  }
  NC::FactoryThreadPool::enable( NC::ThreadCount{ 0 } );

  //A factory warning and returning an existing object: the same object as
  //the standard one, but with the warning (also when taken from the cache),
  //which the standard one does not get:
  for ( int i : { 1, 2 } ) {
    auto scW = NCF::createScatter( NC::MatCfg( "warnB.ncmat;scatfactory=warnscatfact" ) );
    auto scB = NCF::createScatter( NC::MatCfg( "warnB.ncmat" ) );
    std::cout << "creation " << i << ": ";
    show( "scatter B via warnscatfact", NCF::warnings( scW ) );
    std::cout << "creation " << i << ": ";
    show( "standard scatter B", NCF::warnings( scB ) );
    nc_assert_always( scW.get() == scB.get() );
    nc_assert_always( NCF::warnings( scW ).size() == 2 );
    nc_assert_always( NCF::warnings( scB ).size() == 1 );
  }
  return 0;
}
