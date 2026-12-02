#ifndef NCrystal_CIFToNCMAT_hh
#define NCrystal_CIFToNCMAT_hh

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

#include "NCrystal/internal/cif/NCCIFLoad.hh"

namespace NCRYSTAL_NAMESPACE {

  namespace CIF {

    ////////////////////////////////////////////////////////////////
    // NCMAT data (v8) from crystals loaded from CIF data (cf.    //
    // loadCrystal), with a header describing the crystal and its //
    // source.                                                    //
    ////////////////////////////////////////////////////////////////

    //Description lines of source metadata (title, authors with journal and
    //year, DOI, CIF creation, and the COD or MP entry, with multi-line values
    //split into lines):
    VectS describeSourceMetaData( const SourceMetaData& );

    //Lines describing the crystal, its source, notices and warnings, for the
    //header of e.g. NCMAT text (each starting with prefix, if given):
    VectS headerComments( const CrystalSpec&, StrView prefix = NullOpt );

    struct NCMATWriteCfg final {
      //Debye temperature for atom roles without displacements:
      Temperature fallbackDebyeTemp = Temperature{ 300.0 };
      //Atom data lines (e.g. "Si 28.09u 4.1491fm 0.004b 0.171b"), written
      //first in the @ATOMDB section:
      VectS atomData;
    };

    //NCMAT text of the crystal:
    std::string writeNCMAT( const CrystalSpec&, const NCMATWriteCfg& );

  }
}

#endif
