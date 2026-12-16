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

#include "NCrystal/internal/vdos/NCVDOSLux.hh"

namespace NC=NCrystal;

namespace NCRYSTAL_NAMESPACE {
  namespace VDOS {
    namespace {
      //Bits: 0-6 lvl, 8 no grouping (raw 100+lvl):
      constexpr unsigned noGroupingBit = 256u;

      int vdosluxEncodeRaw( unsigned lvl, bool noGrouping )
      {
        return static_cast<int>(lvl) + ( noGrouping ? 100 : 0 );
      }

      unsigned vdosluxDecodeRaw( int rawval )
      {
        if ( rawval >= 0 && rawval <= 6 )
          return static_cast<unsigned>(rawval);
        if ( rawval >= 100 && rawval <= 106 )
          return static_cast<unsigned>(rawval-100) | noGroupingBit;
        NCRYSTAL_THROW2(BadInput,"Invalid vdoslux value: "<<rawval);
      }
    }
  }
}

NC::VDOS::VDOSLux::VDOSLux( int rawval )
  : m_v(vdosluxDecodeRaw(rawval))
{
  nc_assert( lvl() <= 6u );
  nc_assert( raw() == rawval );
}

//NB: Keep this carefully synchronised with the vdoslux implementation in
//NCCfgVars.hh.

NC::VDOS::VDOSLux::VDOSLux()
  : m_v( 3u )
{
  nc_assert( *this == VDOSLux(3) );
}

int NC::VDOS::VDOSLux::raw() const
{
  return vdosluxEncodeRaw( lvl(), static_cast<bool>( m_v & noGroupingBit ) );
}

NC::VDOS::VDOSLux NC::VDOS::VDOSLux::reduceLvl( unsigned v ) const
{
  return VDOSLux( vdosluxEncodeRaw( ( lvl() > v ? lvl() - v : 0u ),
                                    static_cast<bool>( m_v & noGroupingBit ) ) );
}

bool NC::VDOS::VDOSLux::allowIsotropicApproximation() const
{
  return !( m_v & noGroupingBit );
}

NC::VDOS::VDOSLux NC::VDOS::VDOSLux::expansionLux() const
{
  return VDOSLux( vdosluxEncodeRaw( lvl(), false ) );
}

