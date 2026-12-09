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


#include "NCrystal/internal/dyninfoutils/NCVDOSDebyeAniso.hh"
#include "NCrystal/internal/dyninfoutils/NCDynInfoUtils.hh"
#include "NCrystal/internal/phys_utils/NCDebyeMSD.hh"
#include "NCrystal/internal/vdos/NCVDOSDebyeXS.hh"
#include "NCrystal/internal/utils/NCMath.hh"

namespace NC = NCrystal;
namespace NCDI = NCrystal::DynInfoUtils;

std::vector<NCDI::DebyeAxis>
NCDI::createDebyeAxes( DebyeTemperature td, Temperature temp, AtomMass mass,
                       const VDOS::DisplacementShapes& shapes )
{
  td.validate();
  temp.validate();
  mass.validate();
  const double msd = debyeIsotropicMSD( td, temp, mass );
  //(weight,eigenvalue) per axis, equal eigenvalues merged:
  std::vector<PairDD> wl;
  double wtot = 0.0;
  for ( const auto& e : shapes.entries() ) {
    wtot += e.weight;
    for ( auto l : e.l )
      wl.emplace_back( e.weight, l );
  }
  std::sort( wl.begin(), wl.end(), []( const PairDD& a, const PairDD& b )
                                   { return a.second > b.second; } );
  std::vector<DebyeAxis> res;
  double lprev = -1.0;
  for ( auto& e : wl ) {
    const double w = e.first / ( 3.0 * wtot );
    if ( e.second == lprev ) {
      res.back().weight += w;
    } else {
      //(largest eigenvalue first, i.e. lowest Debye temperature)
      res.push_back( { w, e.second == 1.0 ? td
                       : debyeTempFromIsotropicMSD( e.second * msd,
                                                    temp, mass ),
                       e.second } );
      lprev = e.second;
    }
  }
  return res;
}

NC::VDOSData NCDI::createVDOSDebyeAxes( Span<const DebyeAxis> axes,
                                        Temperature temperature,
                                        SigmaBound boundXS,
                                        AtomMass elementMassAMU )
{
  nc_assert_always( !axes.empty() );
  if ( axes.size() == 1 )
    return createVDOSDebye( axes.front().debyeTemperature, temperature,
                            boundXS, elementMassAMU );
  //Grid points i*h with h=emax/4000.5, starting 10 points below the lowest
  //Debye energy, so the parabola below the first point is exact. The cliff
  //of each axis becomes a linear ramp over the bin it is in (centred on the
  //cliff for the highest one, as in createVDOSDebye). The other cliffs fall
  //anywhere in their bins, which is why the grid is 4 times finer than that
  //of createVDOSDebye:
  double emin = kInfinity, emax = 0.0;
  for ( auto& a : axes ) {
    const double e = constant_boltzmann * a.debyeTemperature.get();
    emin = ncmin( emin, e );
    emax = ncmax( emax, e );
  }
  const double h = emax / 4000.5;
  const int i0 = ncmax( 1, static_cast<int>( std::floor( emin / h ) ) - 10 );
  VectD vdos_density;
  vdos_density.reserve( 4002 - i0 );
  for ( int i = i0; i <= 4001; ++i ) {
    const double e = i * h;
    double v = 0.0;
    for ( auto& a : axes ) {
      const double ed = constant_boltzmann * a.debyeTemperature.get();
      if ( e < ed )
        v += a.weight * 3.0 * e * e / ( ed * ed * ed );
    }
    vdos_density.push_back( v * emax );
  }
  nc_assert_always( vdos_density.back() == 0.0 );
  return VDOSData( PairDD( i0 * h, 4001.0 * h ),
                   std::move( vdos_density ),
                   temperature, boundXS, elementMassAMU );
}

NC::Temperature
NCDI::calcDebyeAxesEffectiveTemperature( Span<const DebyeAxis> axes,
                                         Temperature temperature )
{
  //(linear in the spectrum)
  StableSum s;
  for ( auto& a : axes )
    s.add( a.weight * debyeEffectiveTemperature( a.debyeTemperature,
                                                 temperature ).dbl() );
  return Temperature{ DoValidate, s.sum() };
}

bool NCDI::usesShapeCorrection( DebyeTemperature td, Temperature temp,
                                AtomMass mass,
                                const VDOS::DisplacementShapes& shapes )
{
  using XS = VDOS::VDOSDebyeXS;
  constexpr double kkk = 1e-3;
  return XS::calcShapeCorrectionGain
    ( td, temp, mass, XS::calcShapeCorrectionWeights( shapes ) ) > kkk;
}

NCDI::VDOSDebyeAxesXS
NCDI::createVDOSDebyeAxesXS( DebyeTemperature td, Temperature temp,
                             AtomMass mass,
                             const VDOS::DisplacementShapes& shapes )
{
  //Directions enter via Gauss rules over the relative msd lambda. The
  //multi-phonon part uses two nodes. The one-phonon part uses three: against
  //kernels of the model, this takes the largest error for hydrogen at an
  //eigenvalue ratio of 4 from 3.1% to 1.7% (293K) and from 5.6% to 4.0%
  //(20K), the rest being the multi-phonon approximation, for 25-30% more
  //time in these tables (a fourth node gains nothing):
  constexpr unsigned kNodesMulti = 2;
  constexpr unsigned kNodesOne = 3;
  VDOSDebyeAxesXS res;
  res.axes = createDebyeAxes( td, temp, mass, shapes );
  const auto& axes = res.axes;
  const auto rule = VDOS::createRelativeMsdRule( shapes, kNodesMulti );
  const double msd = debyeIsotropicMSD( td, temp, mass );
  using XS = VDOS::VDOSDebyeXS;
  using Parts = std::vector<std::pair<double,const IsoXSTable*>>;
  //Multi-phonon part:
  IsoXSTable& multi = res.multiPhonon;
  {
    auto& models = res.multiPhononModels;
    models.reserve( rule.size() );
    Parts parts;
    for ( auto& r : rule ) {
      const auto tdk = ( r.first == 1.0 ? td
                         : debyeTempFromIsotropicMSD( r.first * msd, temp,
                                                      mass ) );
      models.push_back( { tdk, r.second,
                          XS( XS::MultiPhononOnly_t{}, tdk, temp, mass )
                          .createXSTabulation() } );
    }
    for ( auto& m : models )
      parts.emplace_back( m.weight, &m.xs );
    //(a direction has a mix of the axis spectra, not one Debye spectrum:)
    IsoXSTable corr;
    if ( usesShapeCorrection( td, temp, mass, shapes ) ) {
      corr = XS( XS::ShapeCorrection_t{}, td, temp, mass,
                 XS::calcShapeCorrectionWeights( shapes )
                 ).createXSTabulation();
      parts.emplace_back( 1.0, &corr );
    }
    multi = mergeIsoXSTables( parts );
  }
  //One-phonon part of each axis: its Debye-Waller factor is that of the
  //directions, exp(-lambda*W*alpha) (W being the Debye-Waller rate of the
  //isotropic msd), averaged with their squared component along the axis:
  res.dwTerms.reserve( axes.size() );
  res.onePhonon.reserve( axes.size() );
  for ( auto& a : axes ) {
    std::vector<PairDD> dwterms;
    for ( auto& r : VDOS::createRelativeMsdRule( shapes, kNodesOne,
                                                 a.relativeMsd ) )
      dwterms.emplace_back( r.second, r.first );
    res.onePhonon.push_back( XS( XS::OnePhononOnly_t{}, a.debyeTemperature,
                                 temp, mass, td, dwterms )
                             .createXSTabulation() );
    res.dwTerms.push_back( std::move( dwterms ) );
  }
  return res;
}
