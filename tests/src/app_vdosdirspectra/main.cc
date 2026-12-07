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
#include "NCrystal/internal/vdos/NCVDOSEval.hh"
#include "NCrystal/internal/utils/NCMath.hh"
#include "TestLibFpe/FPE.hh"
#include <iostream>

//Tests of the spectra per direction for anisotropic displacements
//(NCVDOSDirSpectra.hh).

namespace NC = NCrystal;
namespace NCV = NCrystal::VDOS;

#define REQUIRE(x) nc_assert_always(x)

namespace {
  using Shapes = NCV::DisplacementShapes;
  using Entries = std::vector<Shapes::Entry>;

  //Shapes from eigenvalues in any order and scale (passed as UijShape):
  Shapes toShapes( Entries v )
  {
    for ( auto& e : v ) {
      NC::UijEigenvalues ev( e.l.array() );
      std::sort( ev.begin(), ev.end() );
      e.l = ev.toShape();
    }
    return Shapes( std::move( v ) );
  }
  const NC::AtomMass mass{ 24.305 };
  constexpr std::size_t npts = 1200;

  //Debye spectrum with cutoff ecut on a grid of npts points up to emax:
  NC::VectD debyeDensity( double ecut, double emax )
  {
    NC::VectD d( npts, 0.0 );
    for ( auto i : NC::ncrange( npts ) ) {
      const double e = emax * double( i + 1 ) / double( npts );
      if ( e < ecut )
        d[i] = 3.0 * e * e / ( ecut * ecut * ecut );
    }
    return d;
  }

  NC::VDOSData spectrum( NC::VectD density, double emax, NC::Temperature t )
  {
    return NC::VDOSData( NC::PairDD( emax / double( npts ), emax ),
                         std::move( density ), t, NC::SigmaBound{ 1.0 },
                         mass );
  }

  double msdOf( const NC::VDOSData& vd )
  {
    return NCV::VDOSEval( vd ).getMSD();
  }

  //Same for a density on the grid up to emax (trailing zeros dropped first):
  double msdOf( NC::VectD density, double emax, NC::Temperature t )
  {
    while ( density[ density.size() - 2 ] == 0.0 )
      density.pop_back();
    const double h = emax / double( npts );
    return msdOf( NC::VDOSData( NC::PairDD( h, h * double( density.size() ) ),
                                std::move( density ), t,
                                NC::SigmaBound{ 1.0 }, mass ) );
  }

  //Properties holding for any input: weights, average spectrum, relative msd
  //values.
  void checkGeneric( const NC::VDOSData& vd, const Shapes& shapes,
                     const NCV::DirectionalSpectra& res )
  {
    const auto rule = NCV::createRelativeMsdRule( shapes, 3 );
    REQUIRE( res.entries.size() == rule.size() );
    const auto& rho = vd.vdos_density();
    NC::VectD avg( rho.size(), 0.0 );
    double wsum = 0.0;
    const double msd = msdOf( vd );
    const double norm = NCV::VDOSEval( vd ).originalIntegral();
    double last = 0.0;
    for ( auto i : NC::ncrange( rule.size() ) ) {
      const auto& e = res.entries[i];
      REQUIRE( NC::floateq( e.weight, rule[i].second, 1e-13, 0.0 ) );
      REQUIRE( NC::floateq( e.relativeMsd, rule[i].first, 1e-13, 0.0 ) );
      REQUIRE( e.vdos.vdos_egrid() == vd.vdos_egrid() );
      REQUIRE( e.vdos.vdos_density().size() == rho.size() );
      wsum += e.weight;
      for ( auto j : NC::ncrange( rho.size() ) ) {
        REQUIRE( e.vdos.vdos_density()[j] >= 0.0 );
        avg[j] += e.weight * e.vdos.vdos_density()[j];
      }
      //All spectra have the normalisation of the input:
      REQUIRE( NC::floateq( NCV::VDOSEval( e.vdos ).originalIntegral(), norm,
                            1e-12, 0.0 ) );
      const double factor = msdOf( e.vdos ) / msd;
      REQUIRE( factor > last );//softer directions have larger displacements
      last = factor;
      //(closer to 1 than the node if the shapes are out of reach)
      const double expected
        = 1.0 + ( e.relativeMsd - 1.0 ) * res.msdFactorScale;
      REQUIRE( NC::ncabs( factor - expected )
               < 2e-3 * NC::ncabs( expected - 1.0 ) + 1e-5 );
    }
    REQUIRE( res.msdFactorsReached ? res.msdFactorScale == 1.0
             : ( res.msdFactorScale >= 0.0 && res.msdFactorScale < 1.0 ) );
    REQUIRE( NC::floateq( wsum, 1.0, 1e-13, 0.0 ) );
    for ( auto j : NC::ncrange( rho.size() ) )
      REQUIRE( NC::floateq( avg[j], rho[j], 1e-12, 1e-300 ) );
  }

  void testIsotropic()
  {
    const double emax = 0.02 * ( 1.0 + 0.5 / npts );
    const auto vd = spectrum( debyeDensity( 0.02, emax ), emax,
                              NC::Temperature{ 300.0 } );
    const Shapes shapes = toShapes( Entries{ { 1.0, { 1.0, 1.0, 1.0 } } } );
    const auto res = NCV::createDirectionalSpectra( vd, shapes );
    REQUIRE( res.entries.size() == 1 && res.msdFactorsReached );
    REQUIRE( res.entries[0].weight == 1.0 );
    REQUIRE( res.entries[0].relativeMsd == 1.0 );
    REQUIRE( res.entries[0].vdos.vdos_density() == vd.vdos_density() );
    std::cout << "isotropic ok" << std::endl;
  }

  //A crystal with one Debye spectrum per axis (two axes with cutoff ea, one
  //with ec): from only the averaged spectrum and the relative msd values of
  //the axes, the spectra of the directions must be the mixes of the two.
  void testDebyeAxes()
  {
    for ( double t : { 20.0, 300.0, 1200.0 } ) {
      for ( double ec : { 0.012, 0.045 } ) {
        const NC::Temperature temp{ t };
        const double ea = 0.025;
        const double emax = NC::ncmax( ea, ec ) * ( 1.0 + 0.5 / npts );
        const auto da = debyeDensity( ea, emax );
        const auto dc = debyeDensity( ec, emax );
        NC::VectD davg( npts );
        for ( auto i : NC::ncrange( npts ) )
          davg[i] = ( 2.0 * da[i] + dc[i] ) / 3.0;
        const auto vd = spectrum( NC::VectD( davg ), emax, temp );
        const double msd = msdOf( vd );
        const double la_raw = msdOf( da, emax, temp ) / msd;
        const double lc_raw = msdOf( dc, emax, temp ) / msd;
        //(sum is 3 up to the discretisation of the steps)
        REQUIRE( NC::floateq( 2.0 * la_raw + lc_raw, 3.0, 2e-3, 0.0 ) );
        const double la = 3.0 * la_raw / ( 2.0 * la_raw + lc_raw );
        const double lc = 3.0 - 2.0 * la;
        const Shapes shapes = toShapes( Entries{ { 1.0, { la, la, lc } } } );
        const auto res = NCV::createDirectionalSpectra( vd, shapes );
        REQUIRE( res.msdFactorsReached );
        checkGeneric( vd, shapes, res );
        const double dmax = *std::max_element( davg.begin(), davg.end() );
        for ( auto& e : res.entries ) {
          const double u = ( e.relativeMsd - la ) / ( lc - la );
          for ( auto i : NC::ncrange( npts ) ) {
            const double expected = ( 1.0 - u ) * da[i] + u * dc[i];
            const double dev = NC::ncabs( e.vdos.vdos_density()[i] - expected );
            //(the grid point at the lower cutoff may hold part of the step)
            const bool at_cutoff = ( NC::ncabs( emax * ( i + 1.0 ) / npts
                                                - NC::ncmin( ea, ec ) )
                                     < 1.5 * emax / npts );
            REQUIRE( dev < ( at_cutoff ? 1.0 : 1e-3 ) * dmax );
          }
        }
      }
    }
    std::cout << "Debye axes ok" << std::endl;
  }

  void testGeneral()
  {
    //Several sites with different shapes, a spectrum with two bumps:
    const double emax = 0.1;
    NC::VectD d( npts );
    for ( auto i : NC::ncrange( npts ) ) {
      const double x = double( i + 1 ) / double( npts );
      d[i] = x * x * ( 1.0 - x ) * ( 1.0 + 6.0 * NC::ncsquare( x - 0.5 ) );
    }
    d.back() = 0.0;
    const Shapes shapes = toShapes( Entries{ { 2.0, { 0.8, 0.8, 1.4 } },
                                  { 1.0, { 0.6, 1.0, 1.4 } },
                                  { 3.0, { 1.0, 1.0, 1.0 } } } );
    for ( double t : { 5.0, 300.0 } ) {
      const auto vd = spectrum( NC::VectD( d ), emax, NC::Temperature{ t } );
      const auto res = NCV::createDirectionalSpectra( vd, shapes );
      //(at low temperatures less anisotropy is possible)
      REQUIRE( res.entries.size() == 3 );
      REQUIRE( res.msdFactorsReached == ( t > 100.0 ) );
      checkGeneric( vd, shapes, res );
    }
    std::cout << "general ok" << std::endl;
  }

  void testGrids()
  {
    const Shapes shapes = toShapes( Entries{ { 1.0, { 0.7, 1.0, 1.3 } } } );
    const NC::Temperature temp{ 300.0 };
    auto check = [&]( NC::PairDD egrid, NC::VectD d, const Shapes& sh )
    {
      const NC::VDOSData vd( egrid, std::move( d ), temp,
                             NC::SigmaBound{ 1.0 }, mass );
      const auto res = NCV::createDirectionalSpectra( vd, sh );
      REQUIRE( res.msdFactorsReached );
      checkGeneric( vd, sh, res );
    };
    //(the first point must be a multiple of the spacing)
    //First point far above the spacing (much weight in the parabola below):
    check( { 0.024, 0.038 }, { 4.0, 4.3, 5.0, 5.5, 5.2, 3.0, 1.0, 0.0 }, shapes );
    //Very few points:
    check( { 0.01, 0.03 }, { 1.0, 2.0, 0.0 }, shapes );
    //A gap in the spectrum:
    check( { 0.003, 0.03 }, { 1.0, 2.0, 2.5, 0.0, 0.0, 0.0, 3.0, 4.0, 2.0, 0.0 },
           shapes );
    //Shapes very close to isotropic:
    const Shapes nearly = toShapes( Entries{ { 1.0, { 1.0 - 1e-8, 1.0 - 1e-8,
                                           1.0 + 2e-8 } } } );
    check( { 0.00375, 0.03 }, { 1.0, 2.0, 2.5, 2.0, 3.0, 4.0, 2.0, 0.0 },
           nearly );
    std::cout << "grids ok" << std::endl;
  }

  void testTooAnisotropic()
  {
    //A narrow spectrum can not give very different displacements:
    const double emax = 0.03;
    NC::VectD d( npts, 0.0 );
    for ( auto i : NC::ncrange( npts ) ) {
      const double x = double( i + 1 ) / double( npts );
      if ( x > 0.8 && x < 1.0 )
        d[i] = ( x - 0.8 ) * ( 1.0 - x );
    }
    const auto vd = spectrum( NC::VectD( d ), emax, NC::Temperature{ 300.0 } );
    const Shapes shapes = toShapes( Entries{ { 1.0, { 0.4, 0.4, 2.2 } } } );
    const auto res = NCV::createDirectionalSpectra( vd, shapes );
    REQUIRE( !res.msdFactorsReached );
    REQUIRE( res.msdFactorScale > 0.01 && res.msdFactorScale < 0.2 );
    checkGeneric( vd, shapes, res );
    //Mildly anisotropic shapes are fine with the same spectrum:
    const Shapes shapes2 = toShapes( Entries{ { 1.0, { 0.98, 0.98, 1.04 } } } );
    const auto res2 = NCV::createDirectionalSpectra( vd, shapes2 );
    REQUIRE( res2.msdFactorsReached );
    checkGeneric( vd, shapes2, res2 );
    std::cout << "too anisotropic ok" << std::endl;
  }
}

int main()
{
  NCTests::catch_fpe();
  testIsotropic();
  testDebyeAxes();
  testGeneral();
  testGrids();
  testTooAnisotropic();
  return 0;
}
