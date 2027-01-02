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

#include "NCrystal/internal/absorb/NCAbsUtils.hh"
#include "NCrystal/internal/atomdb/NCAtomCurves.hh"
#include "NCrystal/internal/utils/NCIsoXSUtils.hh"

namespace NC = NCrystal;

namespace NCRYSTAL_NAMESPACE {
  namespace AbsUtils {
    namespace {

      bool isConstant( const CubicCurve& curve )
      {
        for ( auto i : ncrange( curve.c.size() ) )
          if ( vectAt( curve.c, i ) != ( i % 4 ? 0.0 : curve.c.front() ) )
            return false;
        return true;
      }

      //Table of xs(e)=y(e)/sqrt(e), where y is the curve. Like y, it is
      //constant outside the range of the curve (up to 1e300eV, as the tail of
      //a table has no 1/sqrt(e) term at high energies):
      IsoXSTable tableFromCurve( const CubicCurve& y )
      {
        nc_assert( y.x.size() >= 2 && y.c.size() == 4 * ( y.x.size() - 1 ) );
        IsoXSTable t;
        t.E = y.x;
        t.q = y.c;
        double ylast = 0.0;//sum of last 4 coefficients
        for ( auto i : ncrange( t.q.size() - 4, t.q.size() ) )
          ylast += vectAt( t.q, i );
        t.E.push_back( 1e300 );
        for ( auto e : { ylast, 0.0, 0.0, 0.0 } )
          t.q.push_back( e );
        t.tail[0] = t.q.front();
        return t;
      }

    }
  }
}

NC::Optional<NC::IsoXSTable>
NC::AbsUtils::createAbsorptionTable( const Info& info )
{
  nc_assert( info.isSinglePhase() );
  std::vector<std::pair<double,AtomCurves::CurvePtr>> curves;
  auto add = [&curves]( double fraction, const AtomData& atom, Temperature teff )
  {
    curves.emplace_back( fraction, AtomCurves::captureXSTimesSqrtE
                         ( atom.createEnergyDependencyData( teff ) ) );
  };
  if ( info.hasDynamicInfo() ) {
    for ( auto& di : info.getDynamicInfoList() )
      add( di->fraction(), di->atomData(), di->effectiveTemperature() );
  } else {
    const Temperature temp = ( info.hasTemperature() ? info.getTemperature()
                               : Temperature{ 293.15 } );
    for ( auto& e : info.getComposition() )
      add( e.fraction, e.atom.data(), temp );
  }

  if ( std::all_of( curves.begin(), curves.end(),
                    []( const std::pair<double,AtomCurves::CurvePtr>& e )
                    { return isConstant( *e.second ); } ) )
    return NullOpt;

  std::vector<IsoXSTable> tables;
  tables.reserve( curves.size() );
  std::vector<std::pair<double,const IsoXSTable*>> input;
  for ( auto& e : curves ) {
    tables.push_back( tableFromCurve( *e.second ) );
    input.emplace_back( e.first, &tables.back() );
  }
  return mergeIsoXSTables( input );
}
