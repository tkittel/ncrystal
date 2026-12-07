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

// Objects released after the function-local static objects of NCrystal are
// destroyed (as in applications keeping NCrystal objects in static objects
// of their own): C API objects and query handles. Should also be free of
// errors and leaks when run under valgrind.

#include "NCrystal/ncrystal.h"
#include "NCrystal/internal/query/NCQuery.hh"
#include <iostream>
#include <sstream>

namespace NC = NCrystal;

namespace {

  std::string query( const NC::Query& q )
  {
    std::ostringstream os;
    NC::JSONQuery( os, q );
    return os.str();
  }

  //Constructed before any function-local static object of NCrystal (which
  //are first constructed in main), and thus destroyed after them:
  struct Late {
    std::vector<ncrystal_info_t> infos;
    std::vector<ncrystal_scatter_t> scatters;
    std::vector<ncrystal_absorption_t> absorptions;
    std::vector<std::string> handles;
    ~Late()
    {
      for ( auto& e : scatters )
        ncrystal_unref( &e );
      for ( auto& e : absorptions )
        ncrystal_unref( &e );
      for ( auto& e : infos )
        ncrystal_unref( &e );
      for ( auto& h : handles )
        query( { "handle", "release", h } );
      std::cout << "released " << infos.size() << " info, "
                << scatters.size() << " scatter and " << absorptions.size()
                << " absorption objects and " << handles.size()
                << " query handles after main" << std::endl;
    }
  };
  Late s_late;
}

int main()
{
  for ( auto cfg : { "Al_sg225.ncmat", "Be_sg194.ncmat;temp=100K",
                     "void.ncmat", "Polyethylene_CH2.ncmat",
                     "Ge_sg227.ncmat;mos=40arcsec;dir1=@crys_hkl:5,1,1@lab:"
                     "0,0,1;dir2=@crys_hkl:0,-1,1@lab:0,1,0",
                     "phases<0.5*Al_sg225.ncmat&0.5*Cu_sg225.ncmat>" } ) {
    s_late.infos.push_back( ncrystal_create_info( cfg ) );
    s_late.scatters.push_back( ncrystal_create_scatter( cfg ) );
    s_late.absorptions.push_back( ncrystal_create_absorption( cfg ) );
    double xs;
    ncrystal_crosssection_nonoriented( ncrystal_cast_abs2proc
                                       ( s_late.absorptions.back() ),
                                       0.025, &xs );
    std::cout << cfg << ": absorption " << xs << " barn at 25meV"
              << std::endl;
  }
  for ( auto txt : { "a", "b", "c" } ) {
    auto r = query( { "test", "handlestore", "A", txt } );
    //(result is {"handle":"ID"}):
    const auto i = r.find( ":\"" ) + 2;
    s_late.handles.push_back( r.substr( i, r.rfind( '"' ) - i ) );
  }
  query( { "handle", "release", s_late.handles.back() } );
  s_late.handles.pop_back();
  std::cout << "handles in use: " << query( { "handle", "count" } )
            << std::endl;
  return 0;
}
