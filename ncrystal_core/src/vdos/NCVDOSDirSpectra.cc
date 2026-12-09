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

#include "NCrystal/internal/vdos/NCVDOSDirSpectra.hh"
#include "NCrystal/internal/vdos/NCVDOSAniso.hh"
#include "NCrystal/internal/utils/NCGaussLegendre.hh"
#include "NCrystal/internal/utils/NCMath.hh"

namespace NC = NCrystal;
namespace NCV = NCrystal::VDOS;

namespace NCRYSTAL_NAMESPACE {
  namespace VDOS {
    namespace {

      //For a density given by its values d_i at the points of a spectrum grid
      //(linear in between, a parabola from 0 below the first point): weights
      //with sum(d_i*norm_i) its integral and sum(d_i*msd_i) proportional to
      //its msd at temperature kT.
      struct NodalWeights { VectD norm, msd; };
      NodalWeights nodalWeights( const PairDD& egrid, std::size_t n, double kT )
      {
        const double e0 = egrid.first;
        const double de = ( egrid.second - e0 ) / ( n - 1 );
        auto msdw = [kT]( double e )
        {
          return 1.0 / ( e * std::tanh( e / ( 2.0 * kT ) ) );
        };
        NodalWeights res;
        res.norm.assign( n, de );
        res.msd.assign( n, 0.0 );
        res.norm.front() = 0.5 * de + e0 / 3.0;
        res.norm.back() = 0.5 * de;
        res.msd.front() = integrateGaussLegendre8( [&]( double e )
        {
          const double u = e / e0;
          return u * u * msdw( e );
        }, 0.0, e0 );
        for ( std::size_t i = 0; i + 1 < n; ++i ) {
          const double a = e0 + i * de;
          vectAt( res.msd, i ) += integrateGaussLegendre8( [&]( double e )
          {
            return ( a + de - e ) / de * msdw( e );
          }, a, a + de );
          vectAt( res.msd, i + 1 ) += integrateGaussLegendre8( [&]( double e )
          {
            return ( e - a ) / de * msdw( e );
          }, a, a + de );
        }
        return res;
      }

      //The softest spectrum which can be taken out of a density given by its
      //values at the grid points: a constant share h of it at the points
      //below point j, h*phi at point j, and none above. It has the given
      //norm, and the given msd per unit norm if the density allows that
      //(reached). Otherwise it is all of the density (h=1) up to where the
      //norm is reached, with a lower msd. Also returned is its msd (as a sum
      //with the nodal weights, like the norm).
      struct SoftestShare {
        std::size_t j;
        double phi, h, msd;
        bool reached;
        double at( std::size_t i ) const
        {
          return i < j ? h : ( i == j ? h * phi : 0.0 );
        }
      };
      SoftestShare findSoftestShare( const VectD& density,
                                     const NodalWeights& w,
                                     double norm, double msd_per_norm )
      {
        const auto n = density.size();
        //The edge (j,phi) is where the modes below it have a given msd per
        //unit norm (highest with only the lowest modes, falling as more are
        //included), or a given norm:
        struct Edge { std::size_t j; double phi, norm_below, msd_below; };
        auto findEdge = [&]( bool by_norm, double target )
        {
          double a = 0.0, c = 0.0;
          for ( auto i : ncrange( n ) ) {
            const double b = vectAt( density, i ) * vectAt( w.msd, i );
            const double d = vectAt( density, i ) * vectAt( w.norm, i );
            if ( !( d > 0.0 ) )
              continue;
            if ( by_norm ? c + d > target : a + b < target * ( c + d ) ) {
              const double phi = ncclamp( by_norm ? ( target - c ) / d
                                          : ( target * c - a )
                                          / ( b - target * d ),
                                          0.0, 1.0 );
              return Edge{ i, phi, c + phi * d, a + phi * b };
            }
            a += b;
            c += d;
          }
          return Edge{ n, 0.0, c, a };
        };
        auto edge = findEdge( false, msd_per_norm );
        if ( edge.norm_below >= norm ) {
          const double h = norm / edge.norm_below;
          return { edge.j, edge.phi, h, h * edge.msd_below, true };
        }
        //Not enough modes below the edge: all modes up to where the norm is
        //reached.
        edge = findEdge( true, norm );
        return { edge.j, edge.phi, 1.0, edge.msd_below, false };
      }
    }
  }
}

NCV::AxisSpectra
NCV::splitSpectrumAmongAxes( const VDOSData& vd,
                             const UijShape& l )
{
#ifndef NDEBUG
  nc_assert_always( vd.vdos_density().size() >= 2 );
  nc_assert_always( vd.vdos_egrid().first > 0.0 );
  nc_assert_always( vd.vdos_egrid().second > vd.vdos_egrid().first );
  nc_assert_always( l[0] > 0.0 && l[0] <= l[1] && l[1] <= l[2] );
  nc_assert_always( floateq( l[0] + l[1] + l[2], 3.0, 1e-12, 0.0 ) );
#endif
  const VectD& rho = vd.vdos_density();
  AxisSpectra res;
  res.relativeMsd = l.array();
  if ( l[0] == l[2] ) {
    res.density = { rho, rho, rho };
    return res;
  }
  const auto n = rho.size();
  const double kT = constant_boltzmann * vd.temperature().dbl();
  const auto w = nodalWeights( vd.vdos_egrid(), n, kT );
  StableSum sum_norm, sum_msd;
  for ( auto i : ncrange( n ) ) {
    sum_norm.add( vectAt( rho, i ) * vectAt( w.norm, i ) );
    sum_msd.add( vectAt( rho, i ) * vectAt( w.msd, i ) );
  }
  const double norm = sum_norm.sum();
  const double msd = sum_msd.sum();

  //The axes from the softest to the stiffest:
  constexpr std::size_t order[3] = { 2, 1, 0 };

  //What is left of the given spectrum (as the sum over the axes not yet
  //served of a third of their spectra), from which the softest axes not
  //yet served (those with equal eigenvalues together, nequal of them) take
  //their share. The stiffest ones get the rest:
  VectD left( rho );
  bool reached = true;
  std::array<double,3> msd_factor_reached;
  for ( std::size_t k = 0; k < 3; ) {
    std::size_t nequal = 1;
    while ( k + nequal < 3 && l[order[k+nequal]] == l[order[k]] )
      ++nequal;
    const double weight = static_cast<double>( nequal ) / 3.0;
    const bool is_last = ( k + nequal == 3 );
    VectD density( n );
    double msd_taken;
    if ( is_last ) {
      StableSum s;
      for ( auto i : ncrange( n ) ) {
        vectAt( density, i ) = vectAt( left, i ) / weight;
        s.add( vectAt( left, i ) * vectAt( w.msd, i ) );
      }
      msd_taken = s.sum();
    } else {
      const auto soft
        = findSoftestShare( left, w, weight * norm,
                            res.relativeMsd[order[k]] * msd / norm );
      //(not reached either if even all that is left is too soft)
      reached = reached && soft.reached && soft.j < n;
      msd_taken = soft.msd;
      for ( auto i : ncrange( n ) ) {
        const double taken = vectAt( left, i ) * soft.at( i );
        vectAt( density, i ) = taken / weight;
        vectAt( left, i ) -= taken;
      }
    }
    for ( std::size_t m = 0; m < nequal; ++m ) {
      msd_factor_reached[order[k+m]] = msd_taken / ( weight * msd );
      res.density[order[k+m]] = density;
    }
    k += nequal;
  }
  if ( !reached )
    res.relativeMsd = msd_factor_reached;
  return res;
}

namespace NCRYSTAL_NAMESPACE {
  namespace VDOS {
    namespace {

      //Model 3 of NCVDOSDirSpectra.hh (all sites treated together):
      DirectionalSpectra
      createSpectraOfSitesTogether( const VDOSData& vd,
                                    const DisplacementShapes& shapes )
      {
      //Three directions: within 0.2% of many for two equal axes (2% with two):
      constexpr unsigned kNodes = 3;
      const auto rule = createRelativeMsdRule( shapes, kNodes );
      const VectD& rho = vd.vdos_density();
      auto spectrum = [&vd]( VectD density )
      {
        return VDOSData( vd.vdos_egrid(), std::move( density ),
                         vd.temperature(), vd.boundXS(),
                         vd.elementMassAMU() );
      };
      DirectionalSpectra res;
      if ( rule.size() == 1 ) {
        res.entries.emplace_back( 1.0, 1.0, spectrum( VectD( rho ) ) );
        return res;
      }
      double lam_lo = kInfinity, lam_hi = 0.0;
      for ( auto& e : shapes.entries() ) {
        for ( auto l : e.l ) {
          lam_lo = ncmin( lam_lo, l );
          lam_hi = ncmax( lam_hi, l );
        }
      }
      nc_assert( lam_lo < 1.0 && lam_hi > 1.0 );
      //Fraction of all modes in the softest direction's spectrum, when the
      //spectra of all directions are written as a mix of it and the stiffest:
      const double frac = ( 1.0 - lam_lo ) / ( lam_hi - lam_lo );

      const auto n = rho.size();
      const double kT = constant_boltzmann * vd.temperature().dbl();
      const auto w = nodalWeights( vd.vdos_egrid(), n, kT );
      StableSum sum_norm, sum_msd;
      for ( auto i : ncrange( n ) ) {
        sum_norm.add( vectAt( rho, i ) * vectAt( w.norm, i ) );
        sum_msd.add( vectAt( rho, i ) * vectAt( w.msd, i ) );
      }
      const double norm = sum_norm.sum();
      const double msd = sum_msd.sum();

      //The softest direction gets a share of the modes below an edge:
      const auto soft = findSoftestShare( rho, w, frac * norm,
                                          lam_hi * msd / norm );
      //If out of reach, the relative msd of any orientation is
      //1+(lambda-1)*scale with scale below 1:
      double scale = 1.0;
      if ( !soft.reached ) {
        const double lam_reached = soft.msd / ( frac * msd );
        scale = ncclamp( ( lam_reached - 1.0 ) / ( lam_hi - 1.0 ), 0.0, 1.0 );
      }
      for ( auto& e : shapes.entries() )
        res.updateMsdRatios( e.l[2] / e.l[0],
                             ( 1.0 + ( e.l[2] - 1.0 ) * scale )
                             / ( 1.0 + ( e.l[0] - 1.0 ) * scale ) );

      //t(E) at the grid points, and the spectra of the nodes:
      VectD t( n );
      for ( auto i : ncrange( n ) )
        vectAt( t, i ) = ( soft.at( i ) / frac - 1.0 ) / ( lam_hi - 1.0 );
      res.entries.reserve( rule.size() );
      for ( auto& node : rule ) {
        VectD density( n );
        for ( auto i : ncrange( n ) )
          vectAt( density, i ) = ncmax( 0.0, vectAt( rho, i )
                                        * ( 1.0 + ( node.first - 1.0 )
                                            * vectAt( t, i ) ) );
        res.entries.emplace_back( node.second, node.first,
                                  spectrum( std::move( density ) ) );
      }
      return res;
      }

      //Model 2 of NCVDOSDirSpectra.hh (each site treated by itself):
      DirectionalSpectra
      createSpectraPerSite( const VDOSData& vd,
                            const DisplacementShapes& shapes,
                            unsigned npoints_triaxial )
      {
        const VectD& rho = vd.vdos_density();
        const auto n = rho.size();
        auto spectrum = [&vd]( VectD density )
        {
          return VDOSData( vd.vdos_egrid(), std::move( density ),
                           vd.temperature(), vd.boundXS(),
                           vd.elementMassAMU() );
        };
        double wtot = 0.0;
        for ( auto& e : shapes.entries() )
          wtot += e.weight;
        DirectionalSpectra res;
        for ( auto& e : shapes.entries() ) {
          const double wsite = e.weight / wtot;
          if ( e.l[0] == e.l[2] ) {
            res.entries.emplace_back( wsite, 1.0, spectrum( VectD( rho ) ) );
            continue;
          }
          const auto axes = splitSpectrumAmongAxes( vd, e.l );
          //(the relative msd values are exactly those of the shape if it
          //is within reach, and need not be ascending otherwise)
          const auto& r = axes.relativeMsd;
          res.updateMsdRatios( e.l[2] / e.l[0],
                               ncmax( r[0], ncmax( r[1], r[2] ) )
                               / ncmin( r[0], ncmin( r[1], r[2] ) ) );
          for ( auto& pt : createPowderAveragePoints( e.l,
                                                      npoints_triaxial ) ) {
            const auto& f = pt.q2fractions;
            VectD density( n );
            for ( auto i : ncrange( n ) )
              vectAt( density, i ) = ( f[0] * vectAt( axes.density[0], i )
                                       + f[1] * vectAt( axes.density[1], i )
                                       + f[2] * vectAt( axes.density[2], i ) );
            //(the eigenvalues of a shape have mean 1)
            res.entries.emplace_back( wsite * pt.weight,
                                      f[0] * e.l[0] + f[1] * e.l[1]
                                      + f[2] * e.l[2],
                                      spectrum( std::move( density ) ) );
          }
        }
        std::stable_sort( res.entries.begin(), res.entries.end(),
                          []( const DirectionalSpectra::Entry& a,
                              const DirectionalSpectra::Entry& b )
                          { return a.relativeMsd < b.relativeMsd; } );
        return res;
      }
    }
  }
}

NCV::DirectionalSpectra
NCV::createDirectionalSpectra( const VDOSData& vd,
                               const DisplacementShapes& shapes,
                               Optional<unsigned> npoints_triaxial )
{
#ifndef NDEBUG
  nc_assert_always( vd.vdos_density().size() >= 2 );
  nc_assert_always( vd.vdos_egrid().first > 0.0 );
  nc_assert_always( vd.vdos_egrid().second > vd.vdos_egrid().first );
  nc_assert_always( !npoints_triaxial.has_value()
                    || npoints_triaxial.value() == 3
                    || npoints_triaxial.value() == 6
                    || npoints_triaxial.value() == 25 );
#endif
  return ( npoints_triaxial.has_value()
           ? createSpectraPerSite( vd, shapes, npoints_triaxial.value() )
           : createSpectraOfSitesTogether( vd, shapes ) );
}
