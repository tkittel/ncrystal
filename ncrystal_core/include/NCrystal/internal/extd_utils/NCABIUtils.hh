#ifndef NCrystal_ABIUtils_hh
#define NCrystal_ABIUtils_hh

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

#include "NCrystal/core/NCDefs.hh"
#include "NCrystal/interfaces/NCProcImpl.hh"

namespace NCRYSTAL_NAMESPACE {

  // ABI-breaking changes to the public NCrystal ABI should be rare and
  // well-tested before being introduced, and should induce a major version
  // number bump of the NCrystal release. To help with this procedure, we should
  // ideally introduce ABI-breaking changes (in particular new virtual methods
  // on interface base classes) protected with NCRYSTAL_ALLOW_ABI_BREAKAGE, and
  // use functions in the present header file, to these new ABI-breaking methods
  // or their ABI-preserving fall-back implementations, as appropriate for a
  // given NCrystal build. This allows us to take advantage of the new features
  // in development builds, but to hopefully be able to postpone the actual ABI
  // breakage to a point when it is most suitable.

  namespace ProcImpl {

    namespace NewABI {
    }
  }
}

#endif
