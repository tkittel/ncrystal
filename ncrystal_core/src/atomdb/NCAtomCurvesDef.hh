#ifndef NCrystal_AtomCurvesDef_hh
#define NCrystal_AtomCurvesDef_hh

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

#include "NCrystal/internal/atomdb/NCAtomDataBuilder.hh"
#include "NCAtomCurvesUtils.hh"
#include <complex>

//Resonances and all else which the energy dependent scattering length and cross
//sections of an element or isotope are calculated from. The data (from
//ENDF/B-VIII.1) and its format are in NCAtomCurvesData.hh.

namespace NCRYSTAL_NAMESPACE {

  namespace AtomCurves {

    //Where the curves agree with the constants of the atom:
    constexpr Temperature kRefTemp{ 293.15 };
    constexpr double kRefEkin = const_ekin_2200m_s.dbl();
    //Resonances up to here (eV), and averages over them above, with a gradual
    //change between the two energies:
    constexpr double kMaxEkin = 1000.0;
    constexpr double kFadeEkin = kMaxEkin * constexpr_sqrt( 0.5 );
    //1/v absorption and constant scattering below this (eV):
    constexpr double kMinEkin = 1e-5;
    //The part of the scattering which is inelastic at any momentum transfer is
    //not calculated above the last energy (gradually from the first, in eV):
    constexpr double kFadeRest[2] = { 14.0, 20.0 };

    //Cubic spline through points, and a straight line above the last one. It is
    //zero without points. Either it has no curvature at the ends, or the third
    //derivative does not change at the second and at the last but one point,
    //which must be halfway between their neighbours (then it is a polynomial if
    //there are less than five points).
    class Spline final {
    public:
      enum class Ends { Natural, Halfway };
      Spline() = default;
      Spline( VectD x, VectD y, Ends );
      ValDer eval( double x ) const;
      const VectD& x() const { return m_x; }
      void addConstant( double );
      bool operator==( const Spline& o ) const { return m_x==o.m_x && m_y==o.m_y; }
    private:
      VectD m_x, m_y, m_d2;
    };

    struct Resonance final {
      using Cplx = std::complex<double>;
      double ekin, hw;//energy E0 and half width W (eV), P=1/(E0-i*W-E)
      int state;//index of spin state, or -1
      double abs[2];//absorption*sqrt(E): abs[0]*Re(P)+abs[1]*Im(P)
      Cplx b;//scattering length: b*P (without state: scattering, as for abs)
      Cplx bsq;//|scattering length|^2: 2*Re(bsq*P)
    };

    struct Nuclide final {
      double fraction;//of all nuclei
      double awr;//mass relative to that of the neutron
      unsigned nstates;//number of spin states (1 or 2)
      double weights[2];//and their weights
      std::vector<Resonance> resonances;
      //As functions of sqrt(E): absorption*sqrt(E), scattering not in a
      //scattering length, and Re(b) and Im(b) of the spin states:
      Spline smooth[6];
      //ln(absorption*sqrt(E)) and ln(scattering) as functions of ln(E), above
      //the resonances:
      Spline average[2];

      //kT/A in eV. Instead of their averages over the thermal motion, smooth
      //curves are evaluated at the average relative speed (squared), which is
      //ekin plus this for absorption and plus twice this for scattering.
      double thermal( Temperature t ) const { return t.kT()/awr; }
      ValDer evalSmooth( unsigned i, double ekin ) const;
      ValDer evalAverage( unsigned i, double ekin ) const;
    };

    using DefinitionData = AtomData::EnergyDependencyDefinitionData;

    //Sums over all nuclides, spin states and resonances: absorption*sqrt(E),
    //scattering length (sqrt(barn)), all scattering (barn), and the part of it
    //which is inelastic at any momentum transfer (since the atom moves while it
    //scatters, the average of |b|^2 is not |average of b|^2). Absorption is
    //averaged over atoms, and all else over collisions (cf. calcShape).
    struct Sums { ValDer abs, re, im, scat, rest; };

    //Absorption*sqrt(E), real part and size of the (never positive) imaginary
    //part of the scattering length, and scattering cross sections: which is not
    //4pi*(re^2+im^2), and all of it. Reactions which excite the nucleus or emit
    //more than one neutron are not included. They do not matter below about
    //1keV, but do in the MeV range.
    struct Values { ValDer abs, re, im, inc, scat; };

    //Data of a natural element or isotope, or nullptr if there is none. It is
    //adjusted to agree with its constants at kRefEkin and kRefTemp:
    //
    // * Scattering length: a constant is added to the scattering lengths of all
    //   isotopes and spin states.
    // * Incoherent: the differences between these scattering lengths change by a
    //   common factor (at most 4). A constant cross section is added if this is
    //   not enough. What is too much is removed by a factor where the incoherent
    //   cross section is below its value at 2200m/s, and by at most twice the
    //   change at 2200m/s elsewhere.
    // * Absorption: the resonances which provide it at 2200m/s, and the 1/v
    //   absorption from elsewhere, change by a factor each. The more they provide,
    //   the more they change.
    std::shared_ptr<const DefinitionData>
    createDefinitionData( const AtomDataBuilder::ElementBuilder& );

    bool sameDefinitionData( const DefinitionData&, const DefinitionData& );

    //The values which follow from the sums. The imaginary part of the
    //scattering length follows from absorption, and scattering above its value
    //at 2200m/s (optical theorem):
    Values valuesFromSums( const DefinitionData&, const Sums&, double ekin );

    //The averages above the resonances. They have the factors which the changes
    //above need at kMaxEkin (at least 0.5 for scattering), which change
    //gradually to 1 at 100keV, about where scattering lengths no longer
    //describe the scattering. The scattering is divided into its parts as it is
    //between 0.5*kMaxEkin and kMaxEkin.
    Values averageValues( const DefinitionData&, double ekin );

  }

  struct AtomData::EnergyDependencyDefinitionData final {
    std::vector<AtomCurves::Nuclide> nuclides;
    double free2bound = 0.0;//ratio of free to bound cross sections
    double incAdd = 0.0;//added to incoherent
    //What else is added to incoherent at 2200m/s, and the value it is added to:
    double incChange = 0.0, incRef = 1.0;
    double scatRef = 0.0;//all scattering at 2200m/s (barn)
    //Above the resonances: factors for absorption and scattering at kMaxEkin,
    //and what an average cross section of 1 barn is divided into:
    double avrAbsFactor = 1.0, avrScatFactor = 1.0;
    double avrRe = 0.0, avrIm = 0.0, avrInc = 0.0;
  };

}

#endif
