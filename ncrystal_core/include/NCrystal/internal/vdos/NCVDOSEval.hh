#ifndef NCrystal_VDOSEval_hh
#define NCrystal_VDOSEval_hh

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

#include "NCrystal/interfaces/NCSABData.hh"

namespace NCRYSTAL_NAMESPACE {

  namespace VDOS {

    class VDOSEval final : private MoveOnly {
    public:

      // Class which provides evaluations of the phonon density function f(E),
      // based on the tabulated points in a VDOSData instance. It also provides
      // derivation of derived quantitied, including those determined by
      // integrations with f(E).
      //
      // The f(E) function is defined by linear interpolation within the
      // provided grid. For energies below the first grid point, the density
      // values will be assumed to scale as the square of the energy - an
      // approximation which should be suitable for solid materials. For
      // energies above the last grid point, densities will be assumed to be 0.
      //
      // The VDOSEval constructor assumes (and will error if not) that the
      // provided VDOS parameterisation has already been regularised (e.g. by
      // the regulariseVDOSGrid function further down).

      VDOSEval( const VDOSData& );
      ~VDOSEval();

      //Handling of a nonzero last density in checkAndStandardiseInput:
      enum class FinalZero { Require, Append };

      //Brings VDOS input (egrid is {emin,emax} or one value per density) to the
      //standard form: excess trailing zeros dropped, exactly one final zero.
      //Throws BadInput if fewer than 5 values remain.
      static void checkAndStandardiseInput( VectD& egrid, VectD& density,
                                            FinalZero );

      //Whether VDOS input is in the standard form of checkAndStandardiseInput:
      static bool isStandardInput( const VectD& egrid, const VectD& density );

      //Basic parameters (npts from emin to emax, npts_extended from 0 to emax):
      struct GridInfo { double emin, emax; unsigned npts, npts_extended; };
      GridInfo getGridInfo() const;

      Temperature temperature() const { return m_temperature; }
      double kT() const { return m_kT; }
      AtomMass elementMassAMU() const;

      //Evaluate f(E) with proper interpolation, extrapolation and
      //normalisation:
      double eval(double energy) const;

      //f(E) is automatically normalised [0,emax]. For debugging purposes, the
      //original value of its integral over that region can be accessed:
      double originalIntegral() const;

      //Estimate various parameters of interest through relevant numerical
      //integrations:
      double calcEffectiveTemperature() const;
      double calcGamma0() const;

      //Heat capacity Cv (at constant volume) in units of the Boltzmann
      //constant, going from 0 at T=0 towards 3 at high temperatures:
      double calcHeatCapacity() const;

      //Harmonic entropy in units of the Boltzmann constant, going from 0 at
      //T=0 towards infinity at high temperatures:
      double calcEntropy() const;

      //Evaluator for the same VDOS at another temperature (cheap, since the
      //temperature-independent data is shared):
      VDOSEval cloneWithTemperature( Temperature ) const;

      //Evaluate the \bar G_1 function (Sjolander1958, eq. II.29) which is used
      //as seed of the phonon expansion procedure of Sjolander1958 in the VDOSGn
      //class. The gamma0 value passed in must be the result of a call to
      //calcGamma0() above:
      double evalG1Symmetric( double energy, double gamma0 ) const;
      double evalG1Asymmetric( double energy, double gamma0 ) const;

      //For energy transfers beyond 200kT it is not numerically safe in usual
      //double precision to calculate G1Asymmetric by calculating G1Symmetric
      //and applying a detailed balance factor manually. Rather the
      //evalG1Asymmetric method should be used separately for both:
      static constexpr double
        numericallySafeG1SymmetricELimitInUnitsOfKT = 200.0;

      //Helper function for evaluating G1Asymmetric at both -energy and +energy,
      //in the safest + efficient way, and returning
      //{G1asym(-energy),G1asym(+energy)}. Assumes energy to be positive!
      PairDD evalG1AsymmetricAtEPair( double energy, double gamma0 ) const;

      //As evalG1AsymmetricAtEPair, but at all points from -emax to +emax of the
      //VDOS grid (see getGridInfo), with each bin split into thicken_factor bins:
      VectD evalG1AsymmetricThickened( unsigned long thicken_factor,
                                       double gamma0 ) const;

      //Estimate mean-squared-displacement for atoms of a given mass. The gamma0
      //value passed in must be the result of a call to calcGamma0() above:
      double getMSD( double gamma0 ) const;
      double getMSD() const { return getMSD( calcGamma0() ); }


      ///////////////////////////////////////////////////////////
      // Enable verbose output (default is disabled unless the //
      // NCRYSTAL_DEBUG_PHONON environment variable is set.    //
      ///////////////////////////////////////////////////////////

      static void enableVerboseOutput(bool status = true);
      static bool verboseOutputEnabled();

    private:
      struct Impl;
      shared_obj<const Impl> m_data;//all except the temperature
      double m_kT;
      Temperature m_temperature;
      static shared_obj<const Impl> createImpl( const VDOSData& );
      VDOSEval( shared_obj<const Impl>, Temperature );
      template <class Fct, class TStableSum>
      static void integrateBinsWithFunction( const Impl&, Fct, TStableSum& );
    };

    ////////////////////////////////////////////////////////////////////////////
    //
    // Utility function for reparameterising a user-provided VDOS to conform to
    // the form required by VDOSEval and VDOSGn.
    //
    // Accepts a VDOS parameterisation (number of egrid points must be same as
    // the number of points in the density vector, or it must be just 2 - which
    // is shorthand for linspace(egrid[0],egrid[1],density.size()).
    //
    // Returns regularised VDOS parameterisation:
    // {regular_egrid,regular_density}.
    //
    // A regular VDOS is characterized by having equidistantly spaced egrid
    // points from emin to emax (both positive), which would coincide with zero
    // if the grid was extended downwards by a whole number of bins. The
    // returned egrid is always specified in the compact form with just two
    // entries, {emin,emax}. Input and returned density are in the standard
    // form of VDOSEval::checkAndStandardiseInput.
    //
    std::pair<VectD,VectD> regulariseVDOSGrid( const VectD& egrid, const VectD& density );

    //VDOSData from a raw VDOS curve (egrid and density as accepted by
    //checkAndStandardiseInput with FinalZero::Append), after standardising and
    //regularising it:
    VDOSData createVDOSDataFromRaw( VectD egrid, VectD density, Temperature,
                                    SigmaBound, AtomMass );

    //Check if grid is already regular within stated tolerance. If it is,
    //returns high-precision corrected emax value, otherwise returns 0.0.
    double checkIsRegularVDOSGrid( const VectD& egrid, const VectD& density, double tolerance=1e-6 );
    double checkIsRegularVDOSGrid( const PairDD& egrid_range, const VectD& density, double tolerance=1e-6 );

  }

}

#endif
