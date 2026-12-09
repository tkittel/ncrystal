#ifndef NCrystal_QueryImpl_hh
#define NCrystal_QueryImpl_hh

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

#include "NCrystal/internal/query/NCQuery.hh"
#include "NCrystal/interfaces/NCSABData.hh"

namespace NCRYSTAL_NAMESPACE {
  namespace QueryImpl {
    //Checks shared by all query entry points (non-empty, no forbidden
    //characters, no leading dashes). Throws BadInput:
    void validateQuery( const Query& );

    //Doubles from 16 hex digits each: the 8 bytes of the IEEE 754 value in
    //little-endian order (as from Python's struct.pack('<d',x).hex()). For
    //passing many numbers to queries exactly and without slow text
    //conversions. Throws BadInput for invalid texts:
    VectD decodeHexDoubles( StrView );

    //Kernel as a JSON dict with alpha, beta, sab, suggested_emax (null
    //unless withSuggestedEmax) and teff (the effective temperature used with
    //the kernel, or null), plus egrid if provided:
    void streamKernelJSON( std::ostream&, const SABData&,
                           bool withSuggestedEmax, Optional<Temperature> teff,
                           const VectD* egrid = nullptr );
  }
}

#endif
