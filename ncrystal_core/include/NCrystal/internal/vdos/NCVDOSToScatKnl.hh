#ifndef NCrystal_VDOSToScatKnl_hh
#define NCrystal_VDOSToScatKnl_hh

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

#include "NCrystal/internal/sab/NCScatKnlData.hh"
#include "NCrystal/internal/vdos/NCVDOSGn.hh"
#include "NCrystal/internal/vdos/NCVDOSLux.hh"
#include "NCrystal/internal/vdos/NCVDOSCache.hh"

namespace NCRYSTAL_NAMESPACE {

  namespace VDOS {

    //////////////////////////////////////////////////////////////////
    // Expand a vibrational density of state (VDOS) spectrum into a //
    // full-blown scattering kernel.                                //
    //////////////////////////////////////////////////////////////////

    //Scale factors for the contributions of phonon orders: ranges of orders
    //[low,high] (no high: all orders from low) with one factor each, and 1
    //for all other orders. Ranges must not overlap. Ranges with factor 1 are
    //dropped, the rest sorted.
    class PhononOrderScaling final {
    public:
      struct Range {
        unsigned low;
        Optional<unsigned> high;
        double factor;
      };
      PhononOrderScaling() = default;//all factors are 1
      explicit PhononOrderScaling( std::vector<Range> );//BadInput if invalid
      bool isTrivial() const { return m_ranges.empty(); }
      const std::vector<Range>& ranges() const { return m_ranges; }
      double factor( unsigned order ) const;
      bool operator<( const PhononOrderScaling& ) const;
      bool operator==( const PhononOrderScaling& ) const;
      bool operator!=( const PhononOrderScaling& o ) const { return !(*this==o); }
      //Format like "2-5:0.5;7-:0" (empty if trivial):
      std::string toString() const;
    private:
      std::vector<Range> m_ranges;
    };

    SAB::ScatKnlData
    createScatteringKernel( const VDOSData&,
                            VDOSLux vdoslux = VDOSLux(),
                            Optional<NeutronEnergy> targetEmax = NullOpt,
                            const PhononOrderScaling& = {},
                            Optional<DisplacementShapesPtr> shapes = NullOpt );

    // If targetEmax is unset, a suitable value depending on the vdoslux level
    // will be chosen. An error occurs in case an explicit requested could not
    // be satisfied.

    // With displacement shapes (anisotropic displacements), the kernel is the
    // weighted sum of the kernels of the spectra along a few directions (cf.
    // NCVDOSDirSpectra.hh).

    // The PhononOrderScaling argument scales the contributions of the Gn
    // functions to S(alpha,beta). For instance, if the coherent single-phonon
    // contribution is modelled elsewhere, the factor of order 1 should be
    // sigma_incoh/(sigma_coh+sigma_incoh). The suggestedEmax of the result is
    // 0 if the factor of the highest order used (of any direction) is 0.

  }
}

#endif
