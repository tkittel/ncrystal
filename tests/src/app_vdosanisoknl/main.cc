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

#include "NCrystal/internal/vdos/NCVDOSToScatKnl.hh"
#include "NCrystal/internal/vdos/NCVDOSAniso.hh"
#include "NCrystal/internal/vdos/NCVDOSCache.hh"
#include "NCrystal/internal/vdos/NCVDOSDirSpectra.hh"
#include "NCrystal/internal/vdos/NCVDOSEval.hh"
#include "NCrystal/internal/sab/NCSABUtils.hh"
#include "NCrystal/internal/utils/NCGaussLegendre.hh"
#include "NCrystal/internal/utils/NCMath.hh"
#include "NCrystal/misc/NCMsgCtrl.hh"
#include "TestLibFpe/FPE.hh"
#include <iostream>

//Tests of S(alpha,beta) made with displacement shapes (createScatteringKernel
//of NCVDOSToScatKnl.hh): sum rules over beta at fixed alpha, and a crystal
//with one Debye spectrum per axis, where the spectrum of every direction is
//known.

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
  std::vector<std::string> s_warnings;

  //Spectrum on n equidistant points up to emax (surplus trailing zeros
  //dropped):
  NC::VDOSData spectrum( NC::VectD density, double emax, double temp,
                         double amu )
  {
    const double de = emax / double( density.size() );
    while ( density.size() > 2 && density[ density.size() - 2 ] == 0.0 )
      density.pop_back();
    return NC::VDOSData( NC::PairDD( de, de * double( density.size() ) ),
                         std::move( density ), NC::Temperature{ temp },
                         NC::SigmaBound{ 1.0 }, NC::AtomMass{ amu } );
  }

  //Kernel at the default vdoslux (or the one passed in), with the shapes of
  //the entries (if any):
  NC::SABData kernel( const NC::VDOSData& vd, const Entries& entries = {},
                      NCV::VDOSLux vdoslux = NCV::VDOSLux() )
  {
    NC::Optional<NCV::DisplacementShapesPtr> sh;
    if ( !entries.empty() )
      sh = NCV::getCachedDisplacementShapes( toShapes( entries ) );
    return NC::SAB::transformKernelToStdFormat
      ( NCV::createScatteringKernel( vd, vdoslux, NC::NullOpt, {}, sh ) );
  }

  //Moments over beta of S at the alpha grid point ia (S is linear between
  //the beta grid points), and the larger S at the two ends of the beta grid
  //relative to the largest S:
  struct Moments { double m0, m1, m2, tail; };
  Moments moments( const NC::SABData& sd, std::size_t ia )
  {
    const auto& bg = sd.betaGrid();
    const auto& sab = sd.sab();
    const auto na = sd.alphaGrid().size();
    NC::StableSum m0, m1, m2;
    double smax = 0.0;
    for ( std::size_t ib = 0; ib + 1 < bg.size(); ++ib ) {
      //Simpson, exact for the cubic integrand of m2:
      const double b0 = bg[ib], b1 = bg[ib+1], bm = 0.5 * ( b0 + b1 );
      const double s0 = sab[ib*na+ia], s1 = sab[(ib+1)*na+ia];
      const double sm = 0.5 * ( s0 + s1 ), h = ( b1 - b0 ) / 6.0;
      smax = NC::ncmax( smax, NC::ncmax( s0, s1 ) );
      m0.add( h * ( s0 + 4.0 * sm + s1 ) );
      m1.add( h * ( s0 * b0 + 4.0 * sm * bm + s1 * b1 ) );
      m2.add( h * ( s0 * b0 * b0 + 4.0 * sm * bm * bm + s1 * b1 * b1 ) );
    }
    const double send = NC::ncmax( sab[ia], sab[(bg.size()-1)*na+ia] );
    return { m0.sum(), m1.sum(), m2.sum(), send / smax };
  }

  //With beta the energy gain in units of kT, A the mass in neutron masses,
  //Teff the effective temperature of the spectrum, and x(alpha) the
  //Debye-Waller exponent of a direction with the msd of the spectrum, the
  //inelastic S of any spectrum has (the elastic part being a delta function
  //at beta=0):
  //  integral of S        = 1 - exp(-x), the rest being elastic,
  //  integral of S*beta   = -alpha/A, the recoil energy,
  //  integral of S*beta^2 = (alpha/A)^2 + 2*(alpha/A)*Teff/T.
  //With shapes the last two are unchanged (the spectra of the directions
  //average to the given one), while the first becomes the average over
  //directions of 1 - exp(-x*lambda), with lambda the relative msd of the
  //direction.
  void testSumRules()
  {
    constexpr std::size_t npts = 60;
    NC::VectD density( npts );
    for ( auto i : NC::ncrange( npts ) ) {
      const double x = double( i + 1 ) / double( npts );
      density[i] = ( x * x * ( 1.0 - x )
                     * ( 1.0 + 6.0 * NC::ncsquare( x - 0.5 ) ) );
    }
    density.back() = 0.0;
    struct Case {
      const char * name;
      double emax, temp, amu;
      Entries entries;
      bool reached;
    };
    const std::vector<Case> cases = {
      { "isotropic", 0.06, 300.0, 24.305, {}, true },
      { "one soft axis", 0.06, 300.0, 24.305,
        { { 1.0, { 0.75, 0.75, 1.5 } } }, true },
      { "one stiff axis", 0.06, 300.0, 24.305,
        { { 1.0, { 1.25, 1.25, 0.5 } } }, true },
      { "three different axes", 0.06, 300.0, 24.305,
        { { 1.0, { 0.6, 1.0, 1.4 } } }, true },
      { "hydrogen on three kinds of sites", 0.15, 300.0, 1.008,
        { { 2.0, { 0.8, 0.8, 1.4 } }, { 1.0, { 0.6, 1.0, 1.4 } },
          { 3.0, { 1.0, 1.0, 1.0 } } }, true },
      { "more anisotropic than the spectrum allows", 0.06, 20.0, 24.305,
        { { 1.0, { 0.4, 0.4, 2.2 } } }, false } };
    for ( auto& c : cases ) {
      const auto vd = spectrum( NC::VectD( density ), c.emax, c.temp, c.amu );
      s_warnings.clear();
      const auto sd = kernel( vd, c.entries );
      //Out of reach shapes give a warning, and relative msd values closer to 1:
      REQUIRE( s_warnings.size() == ( c.reached ? 0 : 1 ) );
      std::vector<NC::PairDD> rule = { { 1.0, 1.0 } };
      double scale = 1.0;
      if ( !c.entries.empty() ) {
        const Shapes shapes = toShapes( c.entries );
        rule = NCV::createRelativeMsdRule( shapes, 8 );//many directions
        //(with one uniaxial site the relative msd of all orientations is
        //1+(lambda-1)*scale when the shape is out of reach)
        const auto dirs = NCV::createDirectionalSpectra( vd, shapes, 6 );
        if ( dirs.msdRatioUsed < dirs.msdRatioAsked ) {
          REQUIRE( c.entries.size() == 1 );
          const auto& l = shapes.entries().front().l;
          const double u = dirs.msdRatioUsed;
          scale = ( u - 1.0 ) / ( ( l[2] - 1.0 ) - u * ( l[0] - 1.0 ) );
        }
      }
      REQUIRE( ( scale == 1.0 ) == c.reached );
      if ( !c.reached )
        REQUIRE( s_warnings.front().find( "can not be fully reproduced" )
                 != std::string::npos );
      const NCV::VDOSEval vdoseval( vd );
      const double kT = NC::constant_boltzmann * c.temp;
      const double x_per_alpha = 2.0 * NC::const_neutron_mass_evc2
        / NC::ncsquare( NC::constant_hbar ) * kT * vdoseval.getMSD();
      const double teff = vdoseval.calcEffectiveTemperature() / c.temp;
      const double amass = c.amu * NC::const_inv_neutron_mass_amu;
      auto inelasticFraction = [&]( double alpha, double msdscale )
      {
        NC::StableSum sum;
        for ( auto& n : rule )
          sum.add( n.second * -std::expm1( -alpha * x_per_alpha
                                           * ( 1.0 + ( n.first - 1.0 )
                                               * msdscale ) ) );
        return sum.sum();
      };
      //Largest deviations over alpha. For comparison also those of the first
      //rule if the shapes are ignored, and if the relative msd values are taken
      //as reached:
      unsigned nalpha = 0;
      double d0 = 0.0, d1 = 0.0, d2 = 0.0, d0_iso = 0.0, d0_unscaled = 0.0;
      const auto na = sd.alphaGrid().size();
      for ( std::size_t ia = 1; ia < na; ia += 7 ) {
        const auto m = moments( sd, ia );
        if ( m.tail > 1e-6 )
          continue;//beta grid does not cover S at this alpha
        ++nalpha;
        const double alpha = sd.alphaGrid()[ia];
        const double recoil = alpha / amass;
        d0 = NC::ncmax( d0, NC::ncabs( m.m0 / inelasticFraction( alpha, scale )
                                       - 1.0 ) );
        d0_iso = NC::ncmax( d0_iso, NC::ncabs
                            ( m.m0 / inelasticFraction( alpha, 0.0 ) - 1.0 ) );
        d0_unscaled = NC::ncmax( d0_unscaled, NC::ncabs
                                 ( m.m0 / inelasticFraction( alpha, 1.0 )
                                   - 1.0 ) );
        d1 = NC::ncmax( d1, NC::ncabs( m.m1 / recoil + 1.0 ) );
        d2 = NC::ncmax( d2, NC::ncabs( ( m.m2 - recoil * recoil )
                                       / ( 2.0 * recoil * teff ) - 1.0 ) );
      }
      REQUIRE( nalpha >= 20 );
      REQUIRE( d0 < 1e-3 );
      REQUIRE( d1 < 2e-3 );
      REQUIRE( d2 < 3e-2 );
      if ( !c.entries.empty() )
        REQUIRE( d0_iso > 3e-3 );
      if ( !c.reached )
        REQUIRE( d0_unscaled > 2e-2 );
      std::cout << "sum rules ok: " << c.name << std::endl;
    }
    //Isotropic shapes give the kernel made without shapes:
    {
      const auto vd = spectrum( NC::VectD( density ), 0.06, 300.0, 24.305 );
      const auto k1 = kernel( vd );
      const auto k2 = kernel( vd, { { 1.0, { 1.0, 1.0, 1.0 } } } );
      REQUIRE( k1.alphaGrid() == k2.alphaGrid() );
      REQUIRE( k1.betaGrid() == k2.betaGrid() );
      REQUIRE( k1.sab() == k2.sab() );
    }
  }

  //The warning for shapes out of reach ends with a hint at vdoslux 0 and 1,
  //where all sites are treated together, unless a higher vdoslux would give
  //the same (a single uniaxial shape).
  void testWarningHint()
  {
    constexpr std::size_t npts = 60;
    NC::VectD density( npts );
    for ( auto i : NC::ncrange( npts ) ) {
      const double x = double( i + 1 ) / double( npts );
      density[i] = x * x * ( 1.0 - x );
    }
    density.back() = 0.0;
    const auto vd = spectrum( NC::VectD( density ), 0.06, 20.0, 24.305 );
    const Entries uniaxial = { { 1.0, { 0.4, 0.4, 2.2 } } };
    const Entries triaxial = { { 1.0, { 0.3, 0.5, 2.2 } } };
    const Entries twoshapes = { { 1.0, { 0.4, 0.4, 2.2 } },
                                { 1.0, { 1.0, 1.0, 1.0 } } };
    const std::string hint = "A higher vdoslux value might help.";
    auto hasHint = [&]( const Entries& e, int vdoslux )
    {
      s_warnings.clear();
      kernel( vd, e, NCV::VDOSLux( vdoslux ) );
      REQUIRE( s_warnings.size() == 1 );
      const auto& w = s_warnings.front();
      return w.size() > hint.size()
        && w.compare( w.size() - hint.size(), hint.size(), hint ) == 0;
    };
    for ( int lux : { 0, 1 } ) {
      REQUIRE( !hasHint( uniaxial, lux ) );
      REQUIRE( hasHint( triaxial, lux ) );
      REQUIRE( hasHint( twoshapes, lux ) );
    }
    REQUIRE( !hasHint( uniaxial, 2 ) );
    REQUIRE( !hasHint( triaxial, 2 ) );
    REQUIRE( !hasHint( twoshapes, 2 ) );
    std::cout << "warning hint ok" << std::endl;
  }

  //Integral over [b0,b1] of the function linear between the (bg_j,s_j):
  double integrate( const NC::VectD& bg, const NC::VectD& s,
                    double b0, double b1 )
  {
    NC::StableSum sum;
    for ( std::size_t j = 0; j + 1 < bg.size(); ++j ) {
      const double lo = NC::ncmax( b0, bg[j] ), hi = NC::ncmin( b1, bg[j+1] );
      if ( !( hi > lo ) )
        continue;
      const double slope = ( s[j+1] - s[j] ) / ( bg[j+1] - bg[j] );
      sum.add( ( s[j] + slope * ( 0.5 * ( lo + hi ) - bg[j] ) ) * ( hi - lo ) );
    }
    return sum.sum();
  }

  //A crystal with the Debye spectrum of cutoff ea along two axes, and that
  //of cutoff ec along the third: a direction with polar cosine mu has the
  //spectrum (1-mu^2)*rho_a+mu^2*rho_c. Given only the average spectrum and
  //the msd of the axes, the kernel must be the average over mu of the
  //kernels of those spectra. Compared are the distributions of beta at fixed
  //alpha (the integral over beta is covered by testSumRules), as the
  //probabilities of 11 intervals of beta.
  void testDebyeCrystal( double temp, double amu, double ea, double ec )
  {
    constexpr std::size_t npts = 600;
    const double emax = NC::ncmax( ea, ec ) * ( 1.0 + 0.5 / npts );
    auto mix = [&]( double wc )
    {
      NC::VectD d( npts );
      for ( auto i : NC::ncrange( npts ) ) {
        const double e = emax * double( i + 1 ) / double( npts );
        d[i] = ( ( e < ea ? ( 1.0 - wc ) * 3.0 * e * e / ( ea * ea * ea )
                   : 0.0 )
                 + ( e < ec ? wc * 3.0 * e * e / ( ec * ec * ec ) : 0.0 ) );
      }
      return spectrum( std::move( d ), emax, temp, amu );
    };
    const double msda = NCV::VDOSEval( mix( 0.0 ) ).getMSD();
    const double msdc = NCV::VDOSEval( mix( 1.0 ) ).getMSD();
    const auto avg = mix( 1.0 / 3.0 );
    s_warnings.clear();
    const auto knl = kernel( avg, { { 1.0, { msda, msda, msdc } } } );
    REQUIRE( s_warnings.empty() );
    //(for comparison: all directions with the average spectrum)
    const auto knl_iso = kernel( avg );
    //Average over mu in [0,1] with the positive nodes of a 16 point rule:
    const auto gl = NC::gaussLegendreRule( 16 );
    std::vector<NC::SABData> refs;
    for ( unsigned q = 0; q < gl.nhalf; ++q )
      refs.push_back( kernel( mix( NC::ncsquare( gl.x[q] ) ) ) );

    const double bmax = emax / ( NC::constant_boltzmann * temp );
    const double edges[] = { -1.2, -0.8, -0.5, -0.3, -0.15, -0.05, 0.0, 0.05,
                             0.15, 0.3, 0.6, 1.2 };
    constexpr std::size_t nbins = sizeof( edges ) / sizeof( edges[0] ) - 1;
    auto binned = [&]( const NC::SABData& sd, double alpha )
    {
      //(S at any alpha with the interpolation used for kernels)
      NC::VectD s;
      for ( auto b : sd.betaGrid() )
        s.push_back( NC::SAB::evalSABOneShot( sd, alpha, b ) );
      NC::VectD v( nbins );
      for ( auto k : NC::ncrange( nbins ) )
        v[k] = integrate( sd.betaGrid(), s, edges[k] * bmax,
                          edges[k+1] * bmax );
      return v;
    };
    auto total = []( const NC::VectD& v )
    {
      NC::StableSum sum;
      for ( auto e : v )
        sum.add( e );
      return sum.sum();
    };
    unsigned nalpha = 0;
    double dev = 0.0, dev_iso = 0.0;
    const auto na = knl.alphaGrid().size();
    for ( std::size_t ia = 10; ia < na; ia += 10 ) {
      const double alpha = knl.alphaGrid()[ia];
      NC::VectD ref( nbins, 0.0 );
      for ( unsigned q = 0; q < gl.nhalf; ++q ) {
        const auto v = binned( refs[q], alpha );
        for ( auto k : NC::ncrange( nbins ) )
          ref[k] += gl.w[q] * v[k];
      }
      const double tref = total( ref );
      if ( tref < 0.05 )
        continue;//little of S is within the intervals at this alpha
      ++nalpha;
      const auto v = binned( knl, alpha ), viso = binned( knl_iso, alpha );
      const double t = total( v ), tiso = total( viso );
      for ( auto k : NC::ncrange( nbins ) ) {
        dev = NC::ncmax( dev, NC::ncabs( v[k] / t - ref[k] / tref ) );
        dev_iso = NC::ncmax( dev_iso,
                             NC::ncabs( viso[k] / tiso - ref[k] / tref ) );
      }
    }
    REQUIRE( nalpha >= 5 );
    REQUIRE( dev < 5e-4 );
    REQUIRE( dev_iso > 5e-3 );
    std::cout << "Debye crystal ok: T=" << temp << "K, mass " << amu
              << "u, cutoffs " << ea << " and " << ec << " eV" << std::endl;
  }
}

int main()
{
  NCTests::catch_fpe();
  NC::setMessageHandler( []( const char* msg, NC::MsgType t )
  {
    if ( t == NC::MsgType::Warning )
      s_warnings.emplace_back( msg );
  } );
  testSumRules();
  testWarningHint();
  testDebyeCrystal( 300.0, 1.008, 0.12, 0.2 );//one stiff axis
  testDebyeCrystal( 30.0, 12.011, 0.08, 0.05 );//one soft axis, cold
  NC::setMessageHandler();
  return 0;
}
