#ifndef NCrystal_AtomDataBuilder_hh
#define NCrystal_AtomDataBuilder_hh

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

  namespace AtomDataBuilder {

    //Coherent scattering length in fm (real part):
    struct ScatLenFM final { double value; };

    using ComponentList = std::vector<AtomData::Component>;

    //Natural element (A=0) or single isotope. Scattering length and cross
    //sections are the values at 2200m/s. Without energyDependency, they are the
    //same at all energies, except for absorption which follows 1/v.
    struct ElementBuilder final {
      unsigned Z = 0;
      unsigned A = 0;
      AtomMass mass;
      ScatLenFM coherentScatLen = { 0.0 };
      SigmaBound incoherentXS;
      SigmaAbsorption captureXS;
      std::shared_ptr<const AtomData::EnergyDependencyDefinitionData> energyDependency;
    };

    AtomDataSP buildAtomData( ElementBuilder&& );

    //Mixture of at least two components, whose fractions must sum to 1:
    AtomDataSP buildAtomData( ComponentList&& );

  }
}

#endif
