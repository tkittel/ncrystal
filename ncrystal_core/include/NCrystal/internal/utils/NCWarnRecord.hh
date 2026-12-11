#ifndef NCrystal_WarnRecord_hh
#define NCrystal_WarnRecord_hh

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

#include "NCrystal/internal/utils/NCMsg.hh"
#include "NCrystal/core/NCVariant.hh"

namespace NCRYSTAL_NAMESPACE {
  namespace Msg {

    //Warnings recorded while making an object, in the order raised. Each entry
    //is either a warning first raised at this level, or the record of a nested
    //object (so each warning text is stored only once):
    class WarningRecord final : private NoCopyMove {
    public:
      using Entry = Variant<std::string,WarningRecordPtr,VariantAllowEmpty::No>;
      using Entries = std::vector<Entry>;
      explicit WarningRecord( Entries&& e ) : m_entries( std::move(e) ) {}
      const Entries& entries() const noexcept { return m_entries; }

      //All warnings, depth-first in order, without repeats:
      VectS flatten() const;

    private:
      Entries m_entries;
    };

  }
}

#endif
