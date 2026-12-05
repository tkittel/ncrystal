#ifndef NCrystal_CIFFact_hh
#define NCrystal_CIFFact_hh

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

#include "NCrystal/internal/cif/NCCIFFactVars.hh"
#include "NCrystal/factories/NCFactRequests.hh"

namespace NCRYSTAL_NAMESPACE {

  namespace CIF {

    //The cif.* variables, as registered by the CIF factory (one shared
    //instance):
    const CIFFactVars& cifFactVars();

    //NCMAT text of the crystal of a request with CIF data, loaded with the
    //cif.* variables of the request (cf. loadCrystal and writeNCMAT). The
    //CIF factory produces its Info from this text. Warnings are also in the
    //text, as comments:
    struct FactoryNCMAT final {
      std::string text;
      VectS warnings;
    };
    FactoryNCMAT factoryNCMAT( const FactImpl::InfoRequest& );

  }
}

#endif
