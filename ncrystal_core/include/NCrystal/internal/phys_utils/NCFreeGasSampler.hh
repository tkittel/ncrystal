#ifndef NCrystal_FreeGasSampler_hh
#define NCrystal_FreeGasSampler_hh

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

#include "NCrystal/core/NCTypes.hh"
#include "NCrystal/internal/phys_utils/NCKinUtils.hh"

////////////////////////////////////////////////////////////////////////////////
// Free-gas scattering sampled as an explicit elastic two-body collision with //
// a target, whose velocity is drawn from a weighted Maxwellian distribution. //
//                                                                            //
// The model is described below in three steps: first why the target velocity //
// in a collision follows this weighted distribution, then how it is sampled, //
// and finally how the outgoing neutron is obtained.                          //
//                                                                            //
// Notation: v_n and V are the velocity vectors of the neutron and target,    //
// and |v_n-V| is the relative speed, i.e. the length of the relative         //
// velocity vector v_n-V.                                                     //
//                                                                            //
// In the rest frame of targets with a given velocity V, the neutron moves    //
// with speed |v_n-V|, so for an energy-independent cross section the         //
// collision rate with these targets is proportional to |v_n-V|.              //
//                                                                            //
// While the target velocities follow a Maxwellian, the velocities of the     //
// targets the neutron collides with therefore follow the Maxwellian weighted //
// by |v_n-V|. Under these assumptions (free atoms, Maxwellian velocities, a  //
// point-like interaction), this reproduces the closed-form free-gas          //
// S(alpha,beta), whose cross sections FreeGasXSProvider provides.            //
//                                                                            //
// The target velocity is sampled with the rejection method. Since the weight //
// |v_n-V| never exceeds |v_n|+|V|, a trial velocity is drawn from the        //
// Maxwellian weighted by |v_n|+|V| (not the plain Maxwellian), which is easy //
// to sample, and accepted with probability |v_n-V|/(|v_n|+|V|). This is the  //
// classic scheme of eqs. 5-7 in [1] (credited there to [2]), also described  //
// in sec. 2.1 and alg. 1 of [3].                                             //
//                                                                            //
// Once a target velocity is accepted, the collision is elastic and the       //
// outgoing neutron direction is isotropic in the centre-of-mass frame.       //
//                                                                            //
// References:                                                                //
//   [1] R.R. Coveyou, R.R. Bate, R.K. Osborn, J. Nucl. Energy 2 (1956)       //
//       153-167, doi:10.1016/0891-3919(55)90030-9.                           //
//   [2] H. Kahn, Rand Corp., private communication.                          //
//   [3] P.K. Romano, J.A. Walsh, Ann. Nucl. Energy 114 (2018) 318-324,       //
//       doi:10.1016/j.anucene.2017.12.044.                                   //
////////////////////////////////////////////////////////////////////////////////

namespace NCRYSTAL_NAMESPACE {

  class FreeGasSampler final {
  public:
    FreeGasSampler( Temperature, AtomMass );

    PairDD sampleAlphaBeta( RNG&, NeutronEnergy ) const;
    DeltaEMuVal_t sampleDeltaEMu( RNG&, NeutronEnergy ) const;

  private:
    struct Coll { double alpha, beta, mu; };
    Coll sampleColl( RNG&, double c ) const;//c=E/kT
    double m_kT, m_invkT, m_A, m_k;//k=1/(1+A)
  };

}

#endif
