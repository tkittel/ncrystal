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
  class DynamicInfo;
  namespace VDOS { class VDOSEval; }
  namespace QueryImpl {
    //Doubles from 16 hex digits each: the 8 bytes of the IEEE 754 value in
    //little-endian order (as from Python's struct.pack('<d',x).hex()). For
    //passing many numbers to queries exactly and without slow text
    //conversions. Throws BadInput for invalid texts:
    VectD decodeHexDoubles( StrView );

    //Kernel as a JSON dict with alpha, beta, sab, suggested_emax (null
    //unless withSuggestedEmax) and teff (the effective temperature used with
    //the kernel, or null), plus egrid if provided. The arrays are huge arrays
    //(see streamJSONHugeDblVect):
    //Type name of a DynamicInfo object: "sterile", "freegas", "scatknl",
    //"vdos", "vdosdebye", or "other" (e.g. for classes from plugins):
    const char * dynInfoTypeName( const DynamicInfo& );

    void streamKernelJSON( std::ostream&, const SABData&,
                           bool withSuggestedEmax, Optional<Temperature> teff,
                           const VectD* egrid = nullptr );

    //VDOS analysis as a JSON dict with msd (Aa^2), debye_temp (K, of
    //the Debye model with the same msd), teff (K), cv and entropy (in units
    //of the Boltzmann constant), gamma0 and integral (of the VDOS before
    //normalisation):
    void streamVDOSAnalysisJSON( std::ostream&, const VDOS::VDOSEval& );

    //Handles of objects kept between queries (e.g. a crystal loaded by one
    //query and used by later ones), with ids like "17" (never reused). The
    //objects derive from HandleBase, and are kept until releaseHandle(id)
    //(e.g. from the Python QueryHandle class in _queryhandle.py). The
    //functions throw BadInput for ids which are invalid, unknown or
    //released, and getHandle also for objects of other types than T. A
    //handle must not be released while it is in use (the reference from
    //getHandle is only valid until then). At program exit all handles are
    //released, and releaseHandle does nothing afterwards (so applications
    //can release their handles late):
    class HandleBase : private NoCopyMove {
    public:
      virtual ~HandleBase() = default;
    };
    std::string addHandle( shared_obj<const HandleBase> );
    template<class T>
    const T& getHandle( const StrView& id );
    void releaseHandle( StrView id );
    std::size_t handleCount();//number of handles not released

    //Implementation detail of getHandle:
    const HandleBase& getHandleBase( StrView id );
  }
}

////////////////////////////////////////////////////////////////////////////////
////////////////////////////////////////////////////////////////////////////////
////                                                                        ////
//// Inline implementations                                                 ////
////                                                                        ////
////////////////////////////////////////////////////////////////////////////////
////////////////////////////////////////////////////////////////////////////////

namespace NCRYSTAL_NAMESPACE {
  namespace QueryImpl {
    template<class T>
    inline const T& getHandle( const StrView& id )
    {
      auto t = dynamic_cast<const T*>( &getHandleBase( id ) );
      if ( !t )
        NCRYSTAL_THROW2(BadInput,"Query handle \"" << id
                        << "\" is of another type");
      return *t;
    }
  }
}

#endif
