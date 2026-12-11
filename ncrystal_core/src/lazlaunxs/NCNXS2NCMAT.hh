#ifndef NCrystal_NXS2NCMAT_hh
#define NCrystal_NXS2NCMAT_hh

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

namespace NCRYSTAL_NAMESPACE {

  //Translation of the content of a .nxs file (the format of the former nxslib
  //plugin) into equivalent NCMAT v8 text. Throws BadInput for invalid input,
  //with messages naming the data source srcname.

  struct NXS2NCMATOptions {
    bool include_nxs_as_comment = false;//add the .nxs input as NCMAT comments
    bool ignore_atomdata = false;//no @ATOMDB (use NCrystal's atom data)
  };

  std::string nxs2ncmat( const std::string& nxs_text,
                         const std::string& srcname,
                         const NXS2NCMATOptions& = {} );

}

#endif
