#ifndef NCrystal_VDOSDebyeSglPhSampler_hh
#define NCrystal_VDOSDebyeSglPhSampler_hh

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

#include "NCrystal/interfaces/NCRNG.hh"
#include "NCrystal/internal/utils/NCSpan.hh"
#include "NCrystal/internal/utils/NCExtraTypes.hh"

namespace NCRYSTAL_NAMESPACE {

  namespace VDOS {

    //Samples scatterings from the one-phonon part of the Debye model, with
    //the Debye-Waller factor replaced by a sum of terms as in the
    //OnePhononOnly_t variant of VDOSDebyeXS (same arguments). The energy
    //transfer comes from an overlay made of the Debye one-phonon function and
    //a bound on the alpha integral (with a term picked in proportion to its
    //overlay), the alpha from its exact distribution. There are no tables: a
    //few tuning parameters of the overlays are kept per term on a grid in
    //log(E/kT) (8 points per decade, ~5 kB), and the bounds hold for any of
    //their values, so the sampling is exact:
    class VDOSDebyeSglPhSampler final : private MoveOnly {
    public:
      VDOSDebyeSglPhSampler( DebyeTemperature, Temperature, AtomMass,
                             DebyeTemperature dwRef,
                             Span<const PairDD> dwTerms );

      //(alpha,beta) as in NCKinUtils.hh:
      PairDD sampleAlphaBeta( RNG&, EDivKT ) const;
      ScatterOutcomeIsotropic sampleScatter( RNG&, NeutronEnergy ) const;

      Temperature temperature() const noexcept { return m_temp; }

    private:
      //Per node of the log(E/kT) grid: rate lam of the exponential of the
      //overlay (and lam*x_D), masses of x^k*exp(-lam*x) on [0,x_D] for
      //k=0,1,0.5,1.5,2.5, coefficients of the e^1.5 and x^1.5 terms, and
      //the slope of the prefactor in E/kT:
      struct Node {
        double lam, lamXD, m0, m1, m05, m15, m25, cP, cR, preSlope;
      };
      //Per Debye-Waller term: overlay weight, rate per unit alpha, and the
      //nodes:
      struct Term {
        double weight, rate, c;
        std::vector<Node> nodes;
      };
      Temperature m_temp;
      double m_kT, m_xD;
      //Masses of x^k*exp(-x) on [0,x_D] for k=0,1,0.5,1.5,2.5:
      double m_mg0, m_mg1, m_mg05, m_mg15, m_mg25;
      double m_lnE0, m_invDl;
      std::size_t m_nNodes;
      std::vector<Term> m_terms;
    };

  }
}

#endif
