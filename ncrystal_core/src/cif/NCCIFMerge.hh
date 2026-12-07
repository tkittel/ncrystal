#ifndef NCrystal_CIFMerge_hh
#define NCrystal_CIFMerge_hh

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

#include "NCrystal/internal/utils/NCMath.hh"

//Private header of the cif component: values of atoms or sites merged into
//one.

namespace NCRYSTAL_NAMESPACE {
  namespace CIF {

    //Occupancy and uiso of entries merged into one (as weighted means: the
    //occupancy weighted by the number of positions, the uiso by the number
    //of atoms). Values are kept exactly if all entries have the same:
    struct MergeEntry final {
      double occupancy;
      Optional<double> uiso;//present for all entries or for none
      double npos;
    };
    std::pair<double,Optional<double>>
    mergedValues( const std::vector<MergeEntry>& );

  }
}

////////////////////////////////////////////////////////////////////////////////
////////////////////////////////////////////////////////////////////////////////
////                                                                        ////
//// Inline implementations                                                 ////
////                                                                        ////
////////////////////////////////////////////////////////////////////////////////
////////////////////////////////////////////////////////////////////////////////

namespace NCRYSTAL_NAMESPACE {
  namespace CIF {

    inline std::pair<double,Optional<double>>
    mergedValues( const std::vector<MergeEntry>& v )
    {
#ifndef NDEBUG
      nc_assert_always( !v.empty() );
      for ( auto& e : v ) {
        nc_assert_always( e.npos > 0.0 && e.occupancy > 0.0 );
        nc_assert_always( e.uiso.has_value() == v.front().uiso.has_value() );
      }
#endif
      auto mean = [&v]( auto value, auto weight )
      {
        const double v0 = value( v.front() );
        bool same = true;
        StableSum sv, sw;
        for ( auto& e : v ) {
          same = same && value( e ) == v0;
          sv.add( value( e ) * weight( e ) );
          sw.add( weight( e ) );
        }
        return same ? v0 : sv.sum() / sw.sum();
      };
      const double occu = mean( []( const MergeEntry& e )
                                { return e.occupancy; },
                                []( const MergeEntry& e )
                                { return e.npos; } );
      if ( !v.front().uiso.has_value() )
        return { occu, NullOpt };
      return { occu, mean( []( const MergeEntry& e )
                           { return e.uiso.value(); },
                           []( const MergeEntry& e )
                           { return e.npos * e.occupancy; } ) };
    }

  }
}

#endif
