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

#include "NCrystal/factories/NCFactImpl.hh"
#include "NCrystal/internal/extd_utils/NCProcCompBldr.hh"

namespace NC = NCrystal;

//////////////////////////////////////////////////////////////////
//
// The standard absorption factory handling multi-phase materials defined at
// the Info level (e.g. if a single NCMAT file produced multiple phases), by
// adding up the absorption of each phase. Like NCStdMPScatFact.cc for
// scattering.
//
//////////////////////////////////////////////////////////////////

namespace NCRYSTAL_NAMESPACE {

  class StdMPAbsFact final : public FactImpl::AbsorptionFactory {
  public:
    const char * name() const noexcept override { return "stdmpabs"; }

    MultiPhaseCapability multiPhaseCapability() const override
    {
      return MultiPhaseCapability::MPOnly;
    }

    Priority query( const FactImpl::AbsorptionRequest& request ) const override
    {
      nc_assert_always( request.info().isMultiPhase() );
      return Priority{ 100 };
    }

    ProcImpl::ProcPtr
    produce( const FactImpl::AbsorptionRequest& request ) const override
    {
      //NB: FactImpl::create rather than globalCreateAbsorption, as phases
      //might themselves be multiphase (cf. NCStdMPScatFact.cc).
      Utils::ProcCompBldr bldr;
      Utils::addPhases( bldr, request,
                        []( const FactImpl::AbsorptionRequest& r )
                        { return FactImpl::create( r ); } );
      return bldr.finalise_absorption();
    }
  };

}

//Finally, a function which can be used to enable the above factory. Note that
//this function is forward declared elsewhere or might be dynamically invoked
//(hence the C-mangling), and its name should not be changed just here:

extern "C" void NCRYSTAL_APPLY_C_NAMESPACE(register_stdmpabs_factory)()
{
  NC::FactImpl::registerFactory( NC::ncmake_unique<NC::StdMPAbsFact>() );
}
