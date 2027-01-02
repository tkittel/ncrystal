#ifndef NCrystal_AbsTabulated_hh
#define NCrystal_AbsTabulated_hh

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

#include "NCrystal/interfaces/NCProcImpl.hh"
#include "NCrystal/internal/utils/NCIsoXSUtils.hh"

namespace NCRYSTAL_NAMESPACE {

  class AbsTabulated final : public ProcImpl::AbsorptionIsotropicMat {
  public:

    //Absorption cross section given by a table (cf. NCIsoXSUtils.hh).

    explicit AbsTabulated( IsoXSTable );

    const char * name() const noexcept override { return "AbsTabulated"; }
    CrossSect crossSectionIsotropic( CachePtr&, NeutronEnergy ) const override;

    //Merges with any absorption process which provides a table:
    std::shared_ptr<Process> createMerged( const Process& other,
                                           double scale_self,
                                           double scale_other ) const override;

    Optional<IsoXSTable> createIsoXSTable() const override;

  protected:
    Optional<std::string> specificJSONDescription() const override;
  private:
    IsoXSEvaluator m_xs;
  };
}

#endif
