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

  bool reached( const NCV::DirectionalSpectra& res )
  {
    return res.msdRatioUsed == res.msdRatioAsked;
  }

  //Properties of model 3 holding for any input: weights, average spectrum,
  //relative msd values.
  void checkGeneric( const NC::VDOSData& vd, const Shapes& shapes,
                     const NCV::DirectionalSpectra& res )
  {
    const auto rule = NCV::createRelativeMsdRule( shapes, 3 );
    REQUIRE( res.entries.size() == rule.size() );
    //The ratios are those of the site where they differ most, with the
    //relative msd of all orientations 1+(lambda-1)*scale:
    double scale = 1.0;
    for ( auto& s : shapes.entries() ) {
      if ( reached( res ) || s.l[2] / s.l[0] != res.msdRatioAsked )
        continue;
      const double u = res.msdRatioUsed;
      scale = ( u - 1.0 ) / ( ( s.l[2] - 1.0 ) - u * ( s.l[0] - 1.0 ) );
    }
    REQUIRE( res.msdRatioUsed <= res.msdRatioAsked );
    for ( auto& s : shapes.entries() ) {
      const double used = ( 1.0 + ( s.l[2] - 1.0 ) * scale )
        / ( 1.0 + ( s.l[0] - 1.0 ) * scale );
      REQUIRE( used * res.msdRatioAsked
               >= res.msdRatioUsed * ( s.l[2] / s.l[0] ) * ( 1.0 - 1e-12 ) );
    }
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
      const double expected = 1.0 + ( e.relativeMsd - 1.0 ) * scale;
      REQUIRE( NC::ncabs( factor - expected )
               < 2e-3 * NC::ncabs( expected - 1.0 ) + 1e-5 );
    }
    REQUIRE( reached( res ) ? scale == 1.0 : ( scale >= 0.0 && scale < 1.0 ) );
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
    const auto res = NCV::createDirectionalSpectra( vd, shapes, NC::NullOpt );
    REQUIRE( res.entries.size() == 1 && reached( res ) );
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
        const auto res = NCV::createDirectionalSpectra( vd, shapes, NC::NullOpt );
        REQUIRE( reached( res ) );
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
      const auto res = NCV::createDirectionalSpectra( vd, shapes, NC::NullOpt );
      //(at low temperatures less anisotropy is possible)
      REQUIRE( res.entries.size() == 3 );
      REQUIRE( reached( res ) == ( t > 100.0 ) );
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
      const auto res = NCV::createDirectionalSpectra( vd, sh, NC::NullOpt );
      REQUIRE( reached( res ) );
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
    const auto res = NCV::createDirectionalSpectra( vd, shapes, NC::NullOpt );
    REQUIRE( !reached( res ) );
    REQUIRE( res.msdRatioAsked == 2.2 / 0.4 );
    REQUIRE( res.msdRatioUsed > 1.01 && res.msdRatioUsed < 1.4 );
    checkGeneric( vd, shapes, res );
    //Mildly anisotropic shapes are fine with the same spectrum:
    const Shapes shapes2 = toShapes( Entries{ { 1.0, { 0.98, 0.98, 1.04 } } } );
    const auto res2 = NCV::createDirectionalSpectra( vd, shapes2, NC::NullOpt );
    REQUIRE( reached( res2 ) );
    checkGeneric( vd, shapes2, res2 );
    std::cout << "too anisotropic ok" << std::endl;
  }

  using L3 = NC::UijShape;

  //Integral of a density on the grid up to emax (trailing zeros dropped
  //first):
  double integralOf( NC::VectD density, double emax, NC::Temperature t )
  {
    while ( density[ density.size() - 2 ] == 0.0 )
      density.pop_back();
    const double h = emax / double( npts );
    return NCV::VDOSEval
      ( NC::VDOSData( NC::PairDD( h, h * double( density.size() ) ),
                      std::move( density ), t, NC::SigmaBound{ 1.0 },
                      mass ) ).originalIntegral();
  }

  //Properties of splitSpectrumAmongAxes holding for any input: the average
  //of the axis spectra, their normalisation, and their msd. Returns whether
  //the relative msd values are those asked for.
  bool checkSplit( const NC::VDOSData& vd, const L3& l,
                   const NCV::AxisSpectra& res )
  {
    const auto& rho = vd.vdos_density();
    const double emax = vd.vdos_egrid().second;
    const double msd = msdOf( vd );
    const double norm = NCV::VDOSEval( vd ).originalIntegral();
    bool asked = true;
    double fsum = 0.0;
    for ( std::size_t i = 0; i < 3; ++i ) {
      const auto& d = res.density[i];
      REQUIRE( d.size() == rho.size() );
      for ( auto v : d )
        REQUIRE( v >= 0.0 );
      REQUIRE( NC::floateq( integralOf( d, emax, vd.temperature() ), norm,
                            1e-12, 0.0 ) );
      const double f = msdOf( d, emax, vd.temperature() ) / msd;
      REQUIRE( NC::ncabs( f - res.relativeMsd[i] )
               < 2e-3 * NC::ncabs( f - 1.0 ) + 1e-5 );
      asked = asked && ( res.relativeMsd[i] == l[i] );
      fsum += res.relativeMsd[i];
      //Equal eigenvalues give equal spectra:
      for ( std::size_t k = 0; k < i; ++k )
        REQUIRE( l[k] != l[i] || res.density[k] == d );
    }
    REQUIRE( NC::floateq( fsum, 3.0, 1e-9, 0.0 ) );
    for ( auto j : NC::ncrange( rho.size() ) )
      REQUIRE( NC::floateq( ( res.density[0][j] + res.density[1][j]
                              + res.density[2][j] ) / 3.0,
                            rho[j], 1e-12, 1e-300 ) );
    return asked;
  }

  void testSplitAmongAxes()
  {
    //A spectrum with two bumps:
    const double emax = 0.1;
    NC::VectD d( npts );
    for ( auto i : NC::ncrange( npts ) ) {
      const double x = double( i + 1 ) / double( npts );
      d[i] = x * x * ( 1.0 - x ) * ( 1.0 + 6.0 * NC::ncsquare( x - 0.5 ) );
    }
    d.back() = 0.0;
    const auto vd = spectrum( NC::VectD( d ), emax, NC::Temperature{ 300.0 } );
    //Isotropic: three times the averaged spectrum.
    {
      const auto res = NCV::splitSpectrumAmongAxes( vd, { 1.0, 1.0, 1.0 } );
      for ( std::size_t i = 0; i < 3; ++i )
        REQUIRE( res.density[i] == d && res.relativeMsd[i] == 1.0 );
    }
    //Uniaxial and triaxial tensors within reach:
    for ( auto& l : { L3{ 0.8, 0.8, 1.4 }, L3{ 0.4, 1.3, 1.3 },
                      L3{ 0.6, 1.0, 1.4 }, L3{ 0.6, 1.1, 1.3 } } )
      REQUIRE( checkSplit( vd, l, NCV::splitSpectrumAmongAxes( vd, l ) ) );
    //Softer axes hold the lowest modes: the stiffest axis has none at the
    //bottom of the spectrum, the softest none at the top.
    {
      const auto res = NCV::splitSpectrumAmongAxes( vd, { 0.6, 1.0, 1.4 } );
      REQUIRE( res.density[2][10] > res.density[1][10] );
      REQUIRE( res.density[1][10] > res.density[0][10] );
      REQUIRE( res.density[2][npts-10] == 0.0 );
      REQUIRE( res.density[1][npts-10] == 0.0 );
      REQUIRE( res.density[0][npts-10] > 0.0 );
    }
    //For a uniaxial tensor the spectra at the powder average points are
    //those of createDirectionalSpectra (also when the tensor is out of reach,
    //cf. testTooAnisotropic):
    NC::VectD narrow( npts, 0.0 );
    for ( auto i : NC::ncrange( npts ) ) {
      const double x = double( i + 1 ) / double( npts );
      if ( x > 0.8 && x < 1.0 )
        narrow[i] = ( x - 0.8 ) * ( 1.0 - x );
    }
    const auto vdnarrow = spectrum( NC::VectD( narrow ), 0.03,
                                    NC::Temperature{ 300.0 } );
    for ( bool isnarrow : { false, true } ) {
      const auto& v = ( isnarrow ? vdnarrow : vd );
      for ( auto& l : { L3{ 0.75, 0.75, 1.5 }, L3{ 0.5, 1.25, 1.25 },
                        L3{ 0.4, 0.4, 2.2 } } ) {
        const auto res = NCV::splitSpectrumAmongAxes( v, l );
        const bool asked = checkSplit( v, l, res );
        const Shapes sh = toShapes( Entries{ { 1.0, l } } );
        const auto dirs = NCV::createDirectionalSpectra( v, sh, NC::NullOpt );
        REQUIRE( asked == reached( dirs ) );
        //(the same from model 2, apart from rounding)
        const auto dirs2 = NCV::createDirectionalSpectra( v, sh, 6 );
        REQUIRE( dirs2.entries.size() == 3 );
        REQUIRE( NC::floateq( dirs2.msdRatioAsked, dirs.msdRatioAsked,
                              1e-12, 0.0 ) );
        REQUIRE( NC::floateq( dirs2.msdRatioUsed, dirs.msdRatioUsed,
                              2e-3, 0.0 ) );
        for ( std::size_t k = 0; k < 3; ++k ) {
          const auto& e1 = dirs.entries[k];
          const auto& e2 = dirs2.entries[k];
          REQUIRE( NC::floateq( e1.weight, e2.weight, 1e-12, 0.0 ) );
          REQUIRE( NC::floateq( e1.relativeMsd, e2.relativeMsd, 1e-12, 0.0 ) );
        }
        const auto pts = NCV::createPowderAveragePoints( l, 3 );
        REQUIRE( pts.size() == 3 && dirs.entries.size() == 3 );
        const double dmax = *std::max_element( v.vdos_density().begin(),
                                               v.vdos_density().end() );
        for ( std::size_t k = 0; k < 3; ++k ) {
          //(the points are ordered by the fraction of the unique axis, the
          //entries by their relative msd)
          const auto& e = dirs.entries[ l[0] == l[1] ? k : 2 - k ];
          const auto& f = pts[k].q2fractions;
          REQUIRE( NC::floateq( e.weight, pts[k].weight, 1e-12, 0.0 ) );
          for ( auto j : NC::ncrange( npts ) ) {
            const double mix = f[0] * res.density[0][j]
              + f[1] * res.density[1][j] + f[2] * res.density[2][j];
            REQUIRE( NC::ncabs( mix - e.vdos.vdos_density()[j] )
                     < 1e-12 * dmax );
          }
        }
      }
    }
    //Triaxial tensors out of reach of the narrow spectrum. The softest axis
    //gets a smaller msd than asked for. The middle axis still gets its own
    //if what is left allows that, with the stiffest axis making up the
    //difference. Otherwise those two get equal spectra.
    {
      const L3 l = { 0.9, 0.98, 1.12 };
      const auto res = NCV::splitSpectrumAmongAxes( vdnarrow, l );
      REQUIRE( !checkSplit( vdnarrow, l, res ) );
      REQUIRE( res.relativeMsd[2] > 1.05 && res.relativeMsd[2] < 1.115 );
      REQUIRE( NC::floateq( res.relativeMsd[1], 0.98, 1e-12, 0.0 ) );
      REQUIRE( res.relativeMsd[0] > 0.905 && res.relativeMsd[0] < 0.95 );
      const L3 l2 = { 0.3, 0.9, 1.8 };
      const auto res2 = NCV::splitSpectrumAmongAxes( vdnarrow, l2 );
      REQUIRE( !checkSplit( vdnarrow, l2, res2 ) );
      REQUIRE( NC::floateq( res2.relativeMsd[2], res.relativeMsd[2],
                            1e-12, 0.0 ) );
      REQUIRE( NC::floateq( res2.relativeMsd[0], res2.relativeMsd[1],
                            1e-12, 0.0 ) );
      REQUIRE( res2.relativeMsd[1] > 0.9 && res2.relativeMsd[1] < 1.0 );
      //Just within reach:
      const L3 l3 = { 0.93, 0.98, 1.09 };
      REQUIRE( checkSplit( vdnarrow, l3,
                           NCV::splitSpectrumAmongAxes( vdnarrow, l3 ) ) );
    }
    //A crystal with a Debye spectrum per axis (three different cutoffs):
    //from only the averaged spectrum and the shape of the tensor, the split
    //gives back the three Debye spectra.
    for ( double t : { 20.0, 300.0, 1200.0 } ) {
      const NC::Temperature temp{ t };
      const std::array<double,3> ecut = { 0.03, 0.02, 0.012 };
      const double em = 0.03 * ( 1.0 + 0.5 / npts );
      std::array<NC::VectD,3> dd;
      NC::VectD davg( npts, 0.0 );
      for ( std::size_t i = 0; i < 3; ++i ) {
        dd[i] = debyeDensity( ecut[i], em );
        for ( auto j : NC::ncrange( npts ) )
          davg[j] += dd[i][j] / 3.0;
      }
      const auto vdavg = spectrum( NC::VectD( davg ), em, temp );
      const double m0 = msdOf( dd[0], em, temp ), m1 = msdOf( dd[1], em, temp );
      const double m2 = msdOf( dd[2], em, temp );
      const double mmean = ( m0 + m1 + m2 ) / 3.0;
      const L3 l = { m0 / mmean, m1 / mmean, m2 / mmean };
      const auto res = NCV::splitSpectrumAmongAxes( vdavg, l );
      REQUIRE( checkSplit( vdavg, l, res ) );
      const double dmax = *std::max_element( davg.begin(), davg.end() );
      for ( std::size_t i = 0; i < 3; ++i ) {
        for ( auto j : NC::ncrange( npts ) ) {
          //(the grid points at the cutoffs may hold part of the steps)
          bool at_cutoff = false;
          for ( auto ec : ecut )
            at_cutoff = at_cutoff || ( NC::ncabs( em * ( j + 1.0 ) / npts - ec )
                                       < 1.5 * em / npts );
          REQUIRE( NC::ncabs( res.density[i][j] - dd[i][j] )
                   < ( at_cutoff ? 1.0 : 1e-3 ) * dmax );
        }
      }
    }
    std::cout << "splitSpectrumAmongAxes ok" << std::endl;
  }

  //Model 2 (each site treated by itself): entries per site, weights, average
  //spectrum, and the msd of the spectra.
  void testPerSite()
  {
    const double emax = 0.1;
    NC::VectD d( npts );
    for ( auto i : NC::ncrange( npts ) ) {
      const double x = double( i + 1 ) / double( npts );
      d[i] = x * x * ( 1.0 - x ) * ( 1.0 + 6.0 * NC::ncsquare( x - 0.5 ) );
    }
    d.back() = 0.0;
    //Uniaxial, triaxial and isotropic sites:
    const Shapes shapes = toShapes( Entries{ { 2.0, { 0.8, 0.8, 1.4 } },
                                  { 1.0, { 0.6, 1.0, 1.4 } },
                                  { 3.0, { 1.0, 1.0, 1.0 } } } );
    for ( double t : { 5.0, 300.0 } ) {
      const auto vd = spectrum( NC::VectD( d ), emax, NC::Temperature{ t } );
      const double msd = msdOf( vd );
      const double norm = NCV::VDOSEval( vd ).originalIntegral();
      for ( unsigned ntri : { 3u, 6u } ) {
        const auto res = NCV::createDirectionalSpectra( vd, shapes, ntri );
        REQUIRE( res.entries.size() == 1 + 3 + ntri );
        //(within reach also at 5 K, unlike with model 3, cf. testGeneral;
        //the triaxial site asks for the largest ratio)
        REQUIRE( reached( res ) );
        REQUIRE( res.msdRatioAsked == 1.4 / 0.6 );
        NC::VectD avg( npts, 0.0 );
        double wsum = 0.0, lsum = 0.0, last = 0.0;
        for ( auto& e : res.entries ) {
          REQUIRE( e.weight > 0.0 && e.relativeMsd >= last );
          last = e.relativeMsd;
          wsum += e.weight;
          lsum += e.weight * e.relativeMsd;
          REQUIRE( e.vdos.vdos_egrid() == vd.vdos_egrid() );
          REQUIRE( NC::floateq( NCV::VDOSEval( e.vdos ).originalIntegral(),
                                norm, 1e-12, 0.0 ) );
          for ( auto j : NC::ncrange( npts ) ) {
            REQUIRE( e.vdos.vdos_density()[j] >= 0.0 );
            avg[j] += e.weight * e.vdos.vdos_density()[j];
          }
          const double f = msdOf( e.vdos ) / msd;
          REQUIRE( NC::ncabs( f - e.relativeMsd )
                   < 2e-3 * NC::ncabs( f - 1.0 ) + 1e-5 );
        }
        REQUIRE( NC::floateq( wsum, 1.0, 1e-13, 0.0 ) );
        REQUIRE( NC::floateq( lsum, 1.0, 1e-13, 0.0 ) );
        for ( auto j : NC::ncrange( npts ) )
          REQUIRE( NC::floateq( avg[j], d[j], 1e-12, 1e-300 ) );
      }
    }
    //One site out of reach at 5 K, next to a milder one: the ratios are
    //those of the site out of reach, whose spectra have msd values closer
    //to each other than asked for.
    {
      const auto vd = spectrum( NC::VectD( d ), emax, NC::Temperature{ 5.0 } );
      const double msd = msdOf( vd );
      const Shapes sh = toShapes( Entries{ { 1.0, { 0.9, 0.9, 1.2 } },
                                { 1.0, { 0.4, 0.4, 2.2 } } } );
      const auto res = NCV::createDirectionalSpectra( vd, sh, 6 );
      REQUIRE( res.entries.size() == 6 && !reached( res ) );
      REQUIRE( res.msdRatioAsked == 2.2 / 0.4 );
      REQUIRE( res.msdRatioUsed > 1.5 && res.msdRatioUsed < 5.0 );
      const double fmax = msdOf( res.entries.back().vdos ) / msd;
      REQUIRE( fmax > 1.2 && fmax < 0.99 * res.entries.back().relativeMsd );
    }
    //Only isotropic sites: the spectrum itself.
    {
      const auto vd = spectrum( NC::VectD( d ), emax, NC::Temperature{ 300.0 } );
      const auto res = NCV::createDirectionalSpectra
        ( vd, toShapes( Entries{ { 1.0, { 1.0, 1.0, 1.0 } } } ), 6 );
      REQUIRE( res.entries.size() == 1 && reached( res ) );
      REQUIRE( res.entries[0].weight == 1.0 );
      REQUIRE( res.entries[0].vdos.vdos_density() == d );
    }
    std::cout << "per site ok" << std::endl;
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
  testSplitAmongAxes();
  testPerSite();
  return 0;
}
