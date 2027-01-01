#ifndef NCrystal_AtomCurves_hh
#define NCrystal_AtomCurves_hh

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

#include "NCrystal/interfaces/NCAtomData.hh"

namespace NCRYSTAL_NAMESPACE {

  namespace AtomCurves {

    //Access to scattering lengths and cross sections of an atom, as functions of
    //the neutron energy (eV). At 2200m/s and 293.15K, they agree with
    //coherentScatLen(), incoherentXS() and captureXS() of the AtomData object
    //which created the EnergyDependencyData.

    using Data = AtomData::EnergyDependencyData;
    using CurvePtr = shared_obj<const CubicCurve>;

    Temperature temperature( const Data& );//effective temperature of the atom
    CurvePtr cohScatLenReal( const Data& );//sqrt(barn)
    CurvePtr cohScatLenImag( const Data& );//sqrt(barn), non-positive (convention)
    CurvePtr incohXS( const Data& );//barn
    CurvePtr captureXSTimesSqrtE( const Data& );//barn*sqrt(eV)

  }
}

#endif
