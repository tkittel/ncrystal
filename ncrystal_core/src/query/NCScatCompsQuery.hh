#ifndef NCrystal_ScatCompsQuery_hh
#define NCrystal_ScatCompsQuery_hh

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

#include "NCrystal/internal/utils/NCStrView.hh"

namespace NCRYSTAL_NAMESPACE {

  namespace ScatCompsQuery {

    //Implementation of the JSON queries:
    //
    //["util","scatcomps",MODE,CFGSTR] and
    //["util","scatcomps",MODE,CFGSTR,TEXTDATA,DATATYPE] (material given as
    //for ["createhandle","matcfg",...]), with MODE:
    //
    //  "detect": the standard scattering components (coh_elas, incoh_elas,
    //    inelas, sans) present in the material, as a list of names.
    //  "check": as {"comps":[..],"ekin":[..],"total":[..],"sum":[..],
    //    "ok":bool}, the components present plus the cross sections (barn) of
    //    the total and of the sum of the components at a few energies (eV),
    //    and whether they agree.
    //
    //The args are the query items following the "scatcomps" key.
    void scatComps( std::ostream&, const std::vector<StrView>& args );

  }

}

#endif
