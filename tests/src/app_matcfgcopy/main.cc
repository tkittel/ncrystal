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

#include "NCrystal/factories/NCMatCfg.hh"
#include "NCrystal/factories/NCFactImpl.hh"
#include <functional>
#include <iostream>

namespace NC = NCrystal;
#define REQUIRE(x) nc_assert_always(x)

namespace {

  //Modifies a copy of cfg with fct, checking that cfg itself is unchanged:
  void testModifiedCopy( const NC::MatCfg& cfg, const char * descr,
                         const std::function<void(NC::MatCfg&)>& fct )
  {
    const std::string orig = cfg.toStrCfg();
    NC::MatCfg c( cfg );
    fct( c );
    std::cout << "  " << descr << ": " << c.toStrCfg() << std::endl;
    REQUIRE( cfg.toStrCfg() == orig );
    REQUIRE( c.toStrCfg() != orig );
  }

  void testCfg( const NC::MatCfg& cfg )
  {
    std::cout << "Original: " << cfg.toStrCfg() << std::endl;
    testModifiedCopy( cfg, "applyStrCfg(\"comp=coh_elas\")",
                      []( NC::MatCfg& c ) { c.applyStrCfg( "comp=coh_elas" ); } );
    testModifiedCopy( cfg, "applyStrCfg(\"temp=300K;vdoslux=2\")",
                      []( NC::MatCfg& c ) { c.applyStrCfg( "temp=300K;vdoslux=2" ); } );
    testModifiedCopy( cfg, "set_temp(500)",
                      []( NC::MatCfg& c ) { c.set_temp( 500.0 ); } );
    testModifiedCopy( cfg, "set_dcutoff(0.5)",
                      []( NC::MatCfg& c ) { c.set_dcutoff( 0.5 ); } );
    testModifiedCopy( cfg, "set_inelas(\"0\")",
                      []( NC::MatCfg& c ) { c.set_inelas( "0" ); } );
    testModifiedCopy( cfg, "copy of modified copy",
                      []( NC::MatCfg& c )
                      {
                        c.set_vdoslux( 1 );
                        const std::string s = c.toStrCfg();
                        NC::MatCfg c2( c );
                        c2.set_vdoslux( 5 );
                        REQUIRE( c.toStrCfg() == s );
                      } );
    //Thinning a copy leaves the original (and its phases) unthinned:
    NC::MatCfg thinned = cfg.cloneThinned();
    REQUIRE( thinned.isThinned() );
    REQUIRE( !cfg.isThinned() );
    if ( cfg.isMultiPhase() )
      for ( auto& ph : cfg.phases() )
        REQUIRE( !ph.second.isThinned() );
  }

  NC::MatCfg rawDataCfg( const char * fn, const char * pars )
  {
    auto td = NC::FactImpl::createTextData( NC::TextDataPath( fn ) );
    return NC::MatCfg::createFromRawData( std::string( td->rawData().begin(),
                                                       td->rawData().end() ),
                                          pars, "ncmat" );
  }
}

int main()
{
  testCfg( NC::MatCfg( "Al_sg225.ncmat;temp=200K" ) );
  testCfg( NC::MatCfg( "phases<0.5*Al_sg225.ncmat;vdoslux=1"
                       "&0.5*Cu_sg225.ncmat>;temp=200K" ) );
  //Multiphase cfg with phases from raw data:
  NC::MatCfg::PhaseList phases;
  phases.emplace_back( 0.3, rawDataCfg( "Al_sg225.ncmat", "temp=200K" ) );
  phases.emplace_back( 0.7, rawDataCfg( "Cu_sg225.ncmat", "vdoslux=1" ) );
  testCfg( NC::MatCfg( phases ) );
  return 0;
}
