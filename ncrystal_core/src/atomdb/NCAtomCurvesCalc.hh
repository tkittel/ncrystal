#ifndef NCrystal_AtomCurvesCalc_hh
#define NCrystal_AtomCurvesCalc_hh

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

#include "NCAtomCurvesDef.hh"
#include <array>

namespace NCRYSTAL_NAMESPACE {

  namespace AtomCurves {

    //Tolerances of the cubics, relative to all scattering (and to its square
    //root for scattering lengths) or to absorption. These are half of 0.01%,
    //0.1% and 1%, as the other half is for the built-in data:
    inline constexpr double curveTolerance( double ekin )
    {
      return ekin <= 5.0 ? 5e-5 : ( ekin <= 20.0 ? 5e-4 : 5e-3 );
    }

    //One number per curve: absorption*sqrt(E), real part and size of the
    //imaginary part of the scattering length, and incoherent scattering:
    enum : unsigned { iAbs, iRe, iIm, iInc };
    constexpr unsigned nCurves = 4;

    //The curves of an element or isotope at the given (effective) temperature:
    std::array<CubicCurve,nCurves>
    calcCurves( const DefinitionData&, Temperature );

  }

}

#endif
