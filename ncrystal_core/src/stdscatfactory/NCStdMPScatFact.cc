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
#include "NCrystal/interfaces/NCProcImpl.hh"
#include "NCrystal/internal/extd_utils/NCProcCompBldr.hh"

namespace NC = NCrystal;

//////////////////////////////////////////////////////////////////
//                                                              //
// The standard Scatter factory handling multi-phase            //
// materials. Note that multiple phases might be defined at the //
// MatCfg level, but can also appear only at the Info level     //
// (e.g. if a single NCMAT file produced multiple phases). This //
// factory deals with the second kind.                          //
//                                                              //
//////////////////////////////////////////////////////////////////

namespace NCRYSTAL_NAMESPACE {

  class StdMPScatFact : public FactImpl::ScatterFactory {
  public:
    const char * name() const noexcept final { return "stdmpscat"; }

    MultiPhaseCapability multiPhaseCapability() const override
    {
      return MultiPhaseCapability::MPOnly;
    }

    Priority query( const FactImpl::ScatterRequest& request ) const final
    {
      nc_assert_always( request.info().isMultiPhase() );
      return Priority{ 100 };
    }

    ProcImpl::ProcPtr produce( const FactImpl::ScatterRequest& request ) const final
    {
      //NB: Using FactImpl::create rather than globalCreateScatter typically
      //used in plugins, since the individual phases might themselves be
      //multiphase, meaning that we actually WANT to chain the call back to
      //ourselves (which globalCreateScatter is designed to prevent).
      Utils::ProcCompBldr bldr;
      Utils::addPhases( bldr, request,
                        []( const FactImpl::ScatterRequest& r )
                        { return FactImpl::create( r ); } );

      //NB: When we add support for SANS physics in NCMAT files (not via
      //@CUSTOM_ sections), we will handle it here.
      return bldr.finalise_scatter();
    }
  };

}

//Finally, a function which can be used to enable the above factory. Note that
//this function is forward declared elsewhere or might be dynamically invoked
//(hence the C-mangling), and its name should not be changed just here:

extern "C" void NCRYSTAL_APPLY_C_NAMESPACE(register_stdmpscat_factory)()
{
  NC::FactImpl::registerFactory(NC::ncmake_unique<NC::StdMPScatFact>());
}
