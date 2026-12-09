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
#include "NCrystal/internal/vdos/NCVDOSEval.hh"
#include "NCrystal/internal/vdos/NCVDOSDirSpectra.hh"
#include "NCrystal/internal/vdos/NCVDOSAniso.hh"
#include "NCrystal/internal/utils/NCMath.hh"
#include "NCrystal/internal/utils/NCGaussLegendre.hh"
#include "TestLibFpe/FPE.hh"
#include <iostream>

//Tests of the model of VDOSDebye entries with anisotropic displacements
//(NCVDOSDebyeAniso.hh).

namespace NC = NCrystal;
namespace NCDI = NCrystal::DynInfoUtils;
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
  const NC::DebyeTemperature td{ 300.0 };
  const NC::AtomMass mass{ 24.305 };

  //Cross section of the entry from the tables of its axes:
  double tableXS( const NCDI::VDOSDebyeAxesXS& ax, double ekin )
  {
    REQUIRE( ax.axes.size() == ax.onePhonon.size() );
    REQUIRE( ax.axes.size() == ax.dwTerms.size() );
    double s = NC::IsoXSEvaluator::oneShotEval( ax.multiPhonon, ekin );
    for ( auto i : NC::ncrange( ax.axes.size() ) )
      s += ax.axes[i].weight
        * NC::IsoXSEvaluator::oneShotEval( ax.onePhonon[i], ekin );
    return s;
  }

  void testAxes()
  {
    for ( double t : { 20.0, 300.0, 1200.0 } ) {
      const NC::Temperature temp{ t };
      const double msd = NC::debyeIsotropicMSD( td, temp, mass );
      //Isotropic: the entry itself:
      {
        const auto a = NCDI::createDebyeAxes
          ( td, temp, mass, toShapes( { { 1.0, { 2.0, 2.0, 2.0 } } } ) );
        REQUIRE( a.size() == 1 && a[0].weight == 1.0
                 && a[0].debyeTemperature == td && a[0].relativeMsd == 1.0 );
      }
      const std::vector<Entries> cases = {
        { { 1.0, { 1.0, 1.0, 2.0 } } },
        { { 1.0, { 0.1, 0.4, 2.5 } } },
        { { 2.0, { 1.0, 1.0, 3.0 } }, { 1.0, { 0.7, 1.0, 1.3 } } } };
      const std::size_t naxes[] = { 2, 3, 5 };
      for ( auto ic : NC::ncrange( cases.size() ) ) {
        const Shapes sh = toShapes( cases[ic] );
        const auto a = NCDI::createDebyeAxes( td, temp, mass, sh );
        REQUIRE( a.size() == naxes[ic] );
        double wsum = 0.0, msdsum = 0.0;
        for ( auto i : NC::ncrange( a.size() ) ) {
          REQUIRE( a[i].weight > 0.0 );
          REQUIRE( i == 0 || a[i].debyeTemperature.dbl()
                   > a[i-1].debyeTemperature.dbl() );
          REQUIRE( i == 0 || a[i].relativeMsd < a[i-1].relativeMsd );
          wsum += a[i].weight;
          msdsum += a[i].weight
            * NC::debyeIsotropicMSD( a[i].debyeTemperature, temp, mass );
        }
        REQUIRE( NC::floateq( wsum, 1.0, 1e-14, 0.0 ) );
        //The axes have the msd of the entry on average:
        REQUIRE( NC::floateq( msdsum, msd, 1e-6, 0.0 ) );
        //The mass does not matter:
        const auto a2 = NCDI::createDebyeAxes( td, temp, NC::AtomMass{ 200.0 },
                                               sh );
        for ( auto i : NC::ncrange( a.size() ) )
          REQUIRE( NC::floateq( a[i].debyeTemperature.dbl(),
                                a2[i].debyeTemperature.dbl(), 1e-6, 0.0 ) );
      }
      //Uniaxial: the axis of the largest eigenvalue first (weight 1/3 here):
      const auto u = NCDI::createDebyeAxes
        ( td, temp, mass, toShapes( { { 1.0, { 1.0, 1.0, 2.0 } } } ) );
      REQUIRE( NC::floateq( u[0].weight, 1.0 / 3.0, 1e-14, 0.0 ) );
      REQUIRE( u[0].debyeTemperature.dbl() < td.dbl()
               && u[1].debyeTemperature.dbl() > td.dbl() );
      REQUIRE( NC::floateq( u[0].relativeMsd, 1.5, 1e-14, 0.0 )
               && NC::floateq( u[1].relativeMsd, 0.75, 1e-14, 0.0 ) );
    }
    std::cout << "createDebyeAxes ok" << std::endl;
  }

  void testSpectrum()
  {
    const NC::Temperature temp{ 300.0 };
    const NC::SigmaBound sb{ 2.0 };
    //One axis: the usual Debye spectrum:
    {
      const std::vector<NCDI::DebyeAxis> one = { { 1.0, td, 1.0 } };
      const auto v1 = NCDI::createVDOSDebyeAxes( one, temp, sb, mass );
      const auto v0 = NCDI::createVDOSDebye( td, temp, sb, mass );
      REQUIRE( v1.vdos_egrid() == v0.vdos_egrid() );
      REQUIRE( v1.vdos_density() == v0.vdos_density() );
      REQUIRE( NCDI::calcDebyeAxesEffectiveTemperature( one, temp )
               == NCDI::debyeEffectiveTemperature( td, temp ) );
    }
    //Several: msd and effective temperature of the averaged spectrum are
    //those of the model (the msd being that of the entry):
    for ( auto& l : { NC::UijShape{ 1.0, 1.0, 2.0 },
                      NC::UijShape{ 0.1, 0.4, 2.5 } } ) {
      const auto axes = NCDI::createDebyeAxes( td, temp, mass,
                                               toShapes( { { 1.0, l } } ) );
      const auto vd = NCDI::createVDOSDebyeAxes( axes, temp, sb, mass );
      REQUIRE( vd.boundXS() == sb && vd.elementMassAMU() == mass );
      const NCV::VDOSEval ve( vd );
      REQUIRE( NC::floateq( ve.getMSD(),
                            NC::debyeIsotropicMSD( td, temp, mass ),
                            2e-3, 0.0 ) );
      const auto teff = NCDI::calcDebyeAxesEffectiveTemperature( axes, temp );
      REQUIRE( NC::floateq( ve.calcEffectiveTemperature(), teff.dbl(),
                            2e-3, 0.0 ) );
    }
    std::cout << "createVDOSDebyeAxes ok" << std::endl;
  }

  //Debye-Waller rate of a Debye spectrum with Debye energy ed: the integral
  //of density(e)*coth(e/2kT)/e. The Debye-Waller factor is exp(-rate*x), with
  //x = hbar^2*Q^2/2M.
  double dwRate( double ed, double kT )
  {
    return NC::integrateGaussLegendre
      ( [ed,kT]( double e )
        { return 3.0 * e / ( ed * ed * ed * std::tanh( 0.5 * e / kT ) ); },
        0.0, ed, 24, 4 );
  }

  //One-phonon cross section per unit bound cross section at neutron energy
  //ekin, of an atom (A neutron masses) with a Debye spectrum of Debye energy
  //ed and the Debye-Waller rate dw (possibly not that of the spectrum), by
  //direct integration over the phonon energy. The integral over x of
  //x*exp(-dw*x) between the kinematic limits is analytical.
  double onePhononDirect( double ekin, double ed, double dw, double kT,
                          double A )
  {
    auto G = [dw]( double x )
    { return ( x / dw + 1.0 / ( dw * dw ) ) * std::exp( -dw * x ); };
    //Phonon energy e, final neutron energy efin:
    auto f = [&G,ekin,ed,kT,A]( double e, double efin, bool absorb )
    {
      const double pop = ( absorb ? 1.0 / std::expm1( e / kT )
                           : -1.0 / std::expm1( -e / kT ) );
      const double sm = std::sqrt( ekin ) - std::sqrt( efin );
      const double sp = std::sqrt( ekin ) + std::sqrt( efin );
      return ( 3.0 * e / ( ed * ed * ed ) ) * pop
        * ( G( sm * sm / A ) - G( sp * sp / A ) );
    };
    const double absorption = NC::integrateGaussLegendre
      ( [&f,ekin]( double e ) { return f( e, ekin + e, true ); },
        0.0, ed, 24, 16 );
    //Emission, in s = sqrt(efin) (smooth at efin=0):
    const double creation = NC::integrateGaussLegendre
      ( [&f,ekin]( double s )
        { return 2.0 * s * f( ekin - s * s, s * s, false ); },
        std::sqrt( NC::ncmax( 0.0, ekin - ed ) ), std::sqrt( ekin ), 24, 16 );
    return ( absorption + creation ) * A / ( 4.0 * ekin );
  }

  void testOnePhonon()
  {
    //The one-phonon part of a direction with squared components n2 along the
    //axes: sum over the axes of n2 times the one-phonon part of the axis
    //spectrum, with the Debye-Waller factor of the direction. Checked by
    //direct integration (no VDOSDebyeXS code).
    using XS = NCV::VDOSDebyeXS;
    for ( double m : { 24.305, 1.008 } ) {
      const NC::AtomMass am{ m };
      const double A = m / NC::const_neutron_mass_amu;
      for ( double t : { 20.0, 300.0 } ) {
        const NC::Temperature temp{ t };
        const double kT = NC::constant_boltzmann * t;
        for ( auto& l : { NC::UijShape{ 0.75, 0.75, 1.5 },
                          NC::UijShape{ 0.4, 0.8, 1.8 } } ) {
          const auto axes = NCDI::createDebyeAxes( td, temp, am,
                                                   toShapes( { { 1.0, l } } ) );
          const std::vector<NC::VectD> dirs = ( axes.size() == 2
            ? std::vector<NC::VectD>{ { 1.0, 0.0 }, { 0.0, 1.0 }, { 0.4, 0.6 } }
            : std::vector<NC::VectD>{ { 1.0, 0.0, 0.0 }, { 0.0, 0.0, 1.0 },
                                      { 0.5, 0.3, 0.2 } } );
          for ( auto& n2 : dirs ) {
            double lam = 0.0, dw = 0.0;
            for ( auto i : NC::ncrange( axes.size() ) ) {
              lam += n2[i] * axes[i].relativeMsd;
              dw += n2[i] * dwRate( NC::constant_boltzmann
                                    * axes[i].debyeTemperature.dbl(), kT );
            }
            for ( double ekin : { 1e-4, 1e-3, 0.01, 0.03, 0.1, 1.0 } ) {
              double v = 0.0, ref = 0.0;
              for ( auto i : NC::ncrange( axes.size() ) ) {
                const std::vector<NC::PairDD> dwterms = { { n2[i], lam } };
                v += XS( XS::OnePhononOnly_t{}, axes[i].debyeTemperature,
                         temp, am, td, dwterms )
                  .sigma( NC::NeutronEnergy{ ekin } );
                ref += n2[i]
                  * onePhononDirect( ekin, NC::constant_boltzmann
                                     * axes[i].debyeTemperature.dbl(),
                                     dw, kT, A );
              }
              REQUIRE( NC::floateq( v, ref, 1e-4, 0.0 ) );
            }
          }
        }
      }
    }
    std::cout << "one-phonon part ok" << std::endl;
  }

  void testUsesShapeCorrection()
  {
    using XS = NCV::VDOSDebyeXS;
    const NC::DebyeTemperature td600{ 600.0 };
    //The correction is used where its certain gain
    //(VDOSDebyeXS::calcShapeCorrectionGain) exceeds 1e-3: for light, cold or
    //strongly anisotropic atoms, never for isotropic or heavy ones:
    auto uses = [&td600]( double amu, double t, const NC::UijShape& l )
    {
      return NCDI::usesShapeCorrection( td600, NC::Temperature{ t },
                                        NC::AtomMass{ amu },
                                        toShapes( { { 1.0, l } } ) );
    };
    REQUIRE( !uses( 1.008, 300.0, { 1.0, 1.0, 1.0 } ) );
    REQUIRE( !uses( 1.008, 300.0, { 0.97, 0.97, 1.06 } ) );
    REQUIRE( uses( 1.008, 300.0, { 0.857, 0.857, 1.286 } ) );
    REQUIRE( uses( 1.008, 30.0, { 0.92, 0.92, 1.16 } ) );
    REQUIRE( !uses( 12.011, 300.0, { 0.857, 0.857, 1.286 } ) );
    REQUIRE( uses( 12.011, 300.0, { 0.5, 0.5, 2.0 } ) );
    REQUIRE( uses( 12.011, 30.0, { 0.857, 0.857, 1.286 } ) );
    REQUIRE( !uses( 207.2, 300.0, { 0.857, 0.857, 1.286 } ) );
    REQUIRE( !uses( 207.2, 1200.0, { 0.5, 0.5, 2.0 } ) );
    REQUIRE( !uses( 207.2, 30.0, { 0.5, 0.5, 2.0 } ) );
    //Hydrogen with a Debye temperature of 1200 K at room temperature gets it
    //from about uzz/uxx=1.2:
    auto usesH = []( double uzz_over_uxx )
    {
      const Shapes sh = toShapes( { { 1.0, { 1.0, 1.0, uzz_over_uxx } } } );
      return NCDI::usesShapeCorrection( NC::DebyeTemperature{ 1200.0 },
                                        NC::Temperature{ 293.15 },
                                        NC::AtomMass{ 1.008 }, sh );
    };
    REQUIRE( !usesH( 1.1 ) );
    REQUIRE( usesH( 1.3 ) );
    for ( double amu : { 1.008, 12.011, 207.2 } ) {
      for ( auto& l : { NC::UijShape{ 0.75, 0.75, 1.5 },
                        NC::UijShape{ 0.6, 0.9, 1.5 } } ) {
        const NC::AtomMass am{ amu };
        const NC::Temperature temp{ 150.0 };
        const Shapes sh = toShapes( { { 1.0, l } } );
        const XS corr( XS::ShapeCorrection_t{}, td600, temp, am,
                       XS::calcShapeCorrectionWeights( sh ) );
        const XS iso( td600, temp, am );
        double rmax = 0.0;
        for ( double u : { 0.3, 0.6, 1.0, 1.5, 2.0, 3.0 } ) {
          const NC::NeutronEnergy e{ u * NC::constant_boltzmann * 600.0 };
          rmax = NC::ncmax( rmax,
                            NC::ncabs( corr.sigma( e ) ) / iso.sigma( e ) );
        }
        //(consistent with the size of the correction at energies around
        //the Debye energy, as far as the fit resolves it)
        const bool used = NCDI::usesShapeCorrection( td600, temp, am, sh );
        REQUIRE( used ? rmax > 3e-4 : rmax < 3e-3 );
      }
    }
    std::cout << "usesShapeCorrection ok" << std::endl;
  }

  void testTables()
  {
    using XS = NCV::VDOSDebyeXS;
    for ( double t : { 20.0, 300.0 } ) {
      const NC::Temperature temp{ t };
      //Isotropic: the VDOSDebyeXS table.
      {
        const Shapes iso = toShapes( { { 1.0, { 1.0, 1.0, 1.0 } } } );
        const auto ax = NCDI::createVDOSDebyeAxesXS( td, temp, mass, iso );
        REQUIRE( ax.onePhonon.size() == 1 );
        const auto ref = XS( td, temp, mass ).createXSTabulation();
        for ( auto e : NC::geomspace( 1e-7, 100.0, 200 ) )
          REQUIRE( NC::floateq( tableXS( ax, e ),
                                NC::IsoXSEvaluator::oneShotEval( ref, e ),
                                1e-11, 0.0 ) );
      }
      //Uniaxial: against a fine direct average over the polar cosine mu
      //(factor lam=lp+(lz-lp)*mu^2): the one-phonon part of each axis with the
      //Debye-Waller rate of each direction and the squared component of the
      //direction along the axis (see testOnePhonon), and the multi-phonon
      //part of the isotropic model with the msd of each direction, plus its
      //correction where it is used:
      for ( auto& lpz : { NC::PairDD{ 0.75, 1.5 }, NC::PairDD{ 1.3, 0.4 },
                          NC::PairDD{ 0.25, 2.5 } } ) {
        const double lp = lpz.first, lz = lpz.second;
        const Shapes sh = toShapes( { { 1.0, { lp, lp, lz } } } );
        const auto axes = NCDI::createDebyeAxes( td, temp, mass, sh );
        const auto ax = NCDI::createVDOSDebyeAxesXS( td, temp, mass, sh );
        const double msd = NC::debyeIsotropicMSD( td, temp, mass );
        const NC::VectD energies = { 1e-5, 1e-3, 0.01, 0.03, 0.1, 1.0, 20.0 };
        NC::VectD ref( energies.size(), 0.0 );
        constexpr int nmu = 60;
        for ( int i = 0; i < nmu; ++i ) {
          const double mu = ( i + 0.5 ) / nmu;
          const double lam = lp + ( lz - lp ) * mu * mu;
          const XS xsm( XS::MultiPhononOnly_t{},
                        NC::debyeTempFromIsotropicMSD( lam * msd, temp, mass ),
                        temp, mass );
          const bool usecorr = NCDI::usesShapeCorrection( td, temp, mass, sh );
          const XS xsc( XS::ShapeCorrection_t{}, td, temp, mass,
                        XS::calcShapeCorrectionWeights( sh ) );
          for ( auto ie : NC::ncrange( energies.size() ) ) {
            const NC::NeutronEnergy e{ energies[ie] };
            double v = xsm.sigma( e ) + ( usecorr ? xsc.sigma( e ) : 0.0 );
            for ( auto& a : axes ) {
              const bool polar = ( ( a.relativeMsd > 1.0 ) == ( lz > 1.0 ) );
              const std::vector<NC::PairDD> dw
                = { { polar ? mu * mu : 1.0 - mu * mu, lam } };
              v += XS( XS::OnePhononOnly_t{}, a.debyeTemperature,
                       temp, mass, td, dw ).sigma( e );
            }
            ref[ie] += v / nmu;
          }
        }
        //(the tables use few directions: less accurate for extreme shapes)
        const double tol = ( lz > 2.0 ? 3e-2 : 2e-3 );
        for ( auto ie : NC::ncrange( energies.size() ) )
          REQUIRE( NC::floateq( tableXS( ax, energies[ie] ),
                                ref[ie], tol, 0.0 ) );
      }
    }
    std::cout << "createVDOSDebyeAxesXS ok" << std::endl;
  }
}

namespace {
  //Kernels of the model are made from its averaged spectrum, which is split
  //among the axes again (createDirectionalSpectra). For a triaxial shape,
  //the spectra which are expanded must be the mixes of the three Debye
  //spectra at the powder average points, up to the grid at the cliffs
  //(compared as the sum of absolute deviations over the grid points,
  //relative to the integral).
  void testKernelSpectra()
  {
    const NC::DebyeTemperature tdh{ 1200.0 };
    const NC::AtomMass am{ 1.008 };
    for ( double t : { 20.0, 293.15 } ) {
      const NC::Temperature temp{ t };
      const NC::UijShape l{ 0.5, 0.9, 1.6 };
      const Shapes shapes = toShapes( { { 1.0, l } } );
      const auto axes = NCDI::createDebyeAxes( tdh, temp, am, shapes );
      REQUIRE( axes.size() == 3 );
      const auto vd = NCDI::createVDOSDebyeAxes( axes, temp,
                                                 NC::SigmaBound{ 1.0 }, am );
      const auto dirs = NC::VDOS::createDirectionalSpectra( vd, shapes, 6 );
      REQUIRE( dirs.entries.size() == 6 );
      REQUIRE( dirs.msdRatioUsed == dirs.msdRatioAsked );
      const auto pts = NC::VDOS::createPowderAveragePoints( l, 6 );
      const auto n = vd.vdos_density().size();
      const double h = ( vd.vdos_egrid().second - vd.vdos_egrid().first )
        / double( n - 1 );
      const double emax = NC::constant_boltzmann
        * axes.back().debyeTemperature.dbl();
      double worst = 0.0;
      for ( auto& e : dirs.entries ) {
        //The point of the entry (the axes are sorted by Debye temperature,
        //i.e. from the softest, the shape from the stiffest):
        const NC::VDOS::PowderAveragePoint * pt = nullptr;
        for ( auto& p : pts ) {
          const double lam = p.q2fractions[0] * l[0] + p.q2fractions[1] * l[1]
            + p.q2fractions[2] * l[2];
          if ( NC::floateq( lam, e.relativeMsd, 1e-12, 0.0 )
               && NC::floateq( p.weight, e.weight, 1e-12, 0.0 ) )
            pt = &p;
        }
        REQUIRE( pt != nullptr );
        NC::StableSum dev, sum;
        for ( auto j : NC::ncrange( n ) ) {
          const double en = vd.vdos_egrid().first + double( j ) * h;
          double v = 0.0;
          for ( std::size_t k = 0; k < 3; ++k ) {
            const double ed = NC::constant_boltzmann
              * axes[k].debyeTemperature.dbl();
            if ( en < ed )
              v += pt->q2fractions[2-k] * 3.0 * en * en / ( ed * ed * ed );
          }
          v *= emax;
          dev.add( NC::ncabs( e.vdos.vdos_density()[j] - v ) );
          sum.add( v );
        }
        worst = NC::ncmax( worst, dev.sum() / sum.sum() );
      }
      //(the sum of absolute deviations relative to the integral: 2.6e-3
      //at 20K and 6.6e-4 at 293K, against 2.1e-2 and 1.0e-2 with the grid
      //of createVDOSDebye)
      REQUIRE( worst < 5e-3 );
    }
    std::cout << "kernel spectra ok" << std::endl;
  }
}

int main()
{
  NCTests::catch_fpe();
  testAxes();
  testSpectrum();
  testOnePhonon();
  testUsesShapeCorrection();
  testTables();
  testKernelSpectra();
  return 0;
}
