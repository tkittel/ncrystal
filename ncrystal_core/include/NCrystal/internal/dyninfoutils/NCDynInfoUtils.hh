#ifndef NCrystal_DynInfoUtils_hh
#define NCrystal_DynInfoUtils_hh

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

#include "NCrystal/interfaces/NCInfo.hh"
#include "NCrystal/interfaces/NCSABData.hh"
#include "NCrystal/internal/vdos/NCVDOSLux.hh"
#include "NCrystal/internal/vdos/NCVDOSCache.hh"
#include "NCrystal/internal/vdos/NCVDOSToScatKnl.hh"

namespace NCRYSTAL_NAMESPACE {

  namespace DynInfoUtils {

    //Options for kernels expanded from a phonon spectrum (VDOS or Debye
    //model): vdoslux as described in NCMatCfg.hh (for VDOSDebye entries with
    //a legacy vdoslux value, the level is reduced by 3 for backwards
    //compatibility), scale factors for the phonon orders, and the maximum
    //neutron energy targeted by the expansion (otherwise the upper end of the
    //energy grid of a VDOS entry, if any, or a default from vdoslux):
    struct KernelOptions {
      KernelOptions() = default;
      KernelOptions( VDOS::VDOSLux l ) : vdoslux( l ) {}
      VDOS::VDOSLux vdoslux;
      VDOS::PhononOrderScaling orderScaling;
      Optional<NeutronEnergy> emax;
    };

    //Access SABData from DynInfo object. This might result in some
    //calculations carried out in order to either convert scattering kernels
    //to the correct format or create it by expansion from a phonon spectrum.
    //This is the kernel used in scattering (except where VDOSDebye entries
    //are treated without kernels, see NCVDOSDebyeGroup.hh). For directly
    //specified kernels, the options must have their default values.
    //
    //Unless useCache=false is set, a MT-safe caching mechanism will be employed
    //behind the scene in order to prevent duplication of work in case of
    //repeated calls. The cache is cleared by the global clearCaches function:
    shared_obj<const SABData>
    extractSABDataFromDynInfo( const DI_ScatKnl*, const KernelOptions& = {},
                               bool useCache = true );

    //Effective temperature and mean-squared displacement associated
    //with a dyninfo, when available. The effective temperature is that used
    //with the kernel at vdoslux (for VDOSDebye entries, with the same
    //displacement shapes as the kernel):
    Optional<Temperature> extractTeffFromDynInfo( const DI_ScatKnl*,
                                                  VDOS::VDOSLux );
    Optional<double> extractMSDFromDynInfo( const DI_ScatKnl* );//[Aa^2]

    //Kernel of the Debye model, as for VDOSDebye entries, with the shapes as
    //from VDOS::prepareInelasticShapes:
    shared_obj<const SABData>
    extractSABDataFromVDOSDebyeModel( DebyeTemperature, Temperature,
                                      SigmaBound, AtomMass,
                                      const KernelOptions& = {},
                                      bool useCache = true,
                                      Optional<VDOS::DisplacementShapesPtr>
                                      shapes = NullOpt );

    //Idealised VDOS based only on Debye temperature:
    VDOSData createVDOSDebye( DebyeTemperature, Temperature,
                              SigmaBound, AtomMass);

    //Effective temperature of the idealised Debye VDOS:
    Temperature debyeEffectiveTemperature( DebyeTemperature, Temperature );

    //Effective temperature of the Debye model of VDOSDebye entries, with the
    //shapes as from VDOS::prepareInelasticShapes (NullOpt: isotropic):
    Temperature calcDebyeModelEffectiveTemperature
    ( DebyeTemperature, Temperature, AtomMass,
      const Optional<VDOS::DisplacementShapesPtr>& );
  }

}




#endif

