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
#include "NCrystal/factories/NCDataSources.hh"
#include "NCrystal/internal/cfgutils/NCFactCfg.hh"
#include "NCrystal/internal/ncmat/NCLoadNCMAT.hh"
#include "NCrystal/internal/utils/NCFileUtils.hh"
#include "NCLazy.hh"
#include "NCNXS2NCMAT.hh"

namespace NC = NCrystal;

///////////////////////////////////////////////////////
//                                                   //
// A small test factory providing a simple .lau/.laz //
// reader (probably not fully functional), and a     //
// factory for .nxs files.                           //
//                                                   //
///////////////////////////////////////////////////////

namespace NCRYSTAL_NAMESPACE {

  namespace {

    class AltLauFact final : public FactImpl::InfoFactory {
    public:
      const char * name() const noexcept override { return "stdlaz"; }

      Priority query( const FactImpl::InfoRequest& request ) const override
      {
        std::string ext = request.getDataType();
        return (ext=="laz"||ext=="lau") ? Priority{100} : Priority::Unable;
      }

      InfoPtr produce( const FactImpl::InfoRequest& request ) const override
      {
        return Lazy::buildInfoFromLazyData(request);
      }
    };

    //Factory for .nxs files, which are translated to NCMAT data:
    class NXSFact final : public FactImpl::InfoFactory {
      FactCfg::VarBool m_ignore_atomdata{
        "nxs", "ignore_atomdata", "Ignore the atom data (scattering lengths,"
        " cross sections, and masses) of the .nxs data, and use NCrystal's"
        " own values instead.", false };
    public:
      const char * name() const noexcept override { return "stdnxs"; }

      std::string cfgVarPrefix() const override { return "nxs"; }
      FactCfg::VarDefList cfgVarDefs() const override
      {
        return { m_ignore_atomdata.def() };
      }

      Priority query( const FactImpl::InfoRequest& request ) const override
      {
        return ( request.getDataType() == "nxs" ? Priority{100}
                 : Priority{Priority::Unable} );
      }

      InfoPtr produce( const FactImpl::InfoRequest& request ) const override
      {
        const std::string fn = basename( request.dataSourceName().str() );
        NXS2NCMATOptions opts;
        opts.ignore_atomdata = m_ignore_atomdata.get( request );
        std::string ncmat;
        try {
          ncmat = nxs2ncmat( request.textData().rawDataCopy(), opts );
        } catch ( Error::BadInput& e ) {
          NCRYSTAL_THROW2( BadInput, "Invalid .nxs data in \"" << fn << "\": "
                           << e.what() );
        }
        TextData td( RawStrData( std::move( ncmat ) ),
                     TextData::DataType{ "ncmat" }, request.dataSourceName() );
        try {
          return makeSO<const Info>( loadNCMAT( td, request ) );
        } catch ( Error::BadInput& e ) {
          NCRYSTAL_THROW2( BadInput, "Invalid .nxs data in \"" << fn << "\""
                           " (error in the NCMAT data generated from it): "
                           << e.what() );
        }
      }
    };
  }
}

//Finally, a function which can be used to enable the above factory. Note that
//this function is forward declared elsewhere or might be dynamically invoked
//(hence the C-mangling), and its name should not be changed just here:

extern "C" void NCRYSTAL_APPLY_C_NAMESPACE(register_stdlaz_factory)()
{
  NC::FactImpl::registerFactory(NC::ncmake_unique<NC::AltLauFact>());
  NC::DataSources::addRecognisedFileExtensions("laz");
  NC::DataSources::addRecognisedFileExtensions("lau");
}

extern "C" void NCRYSTAL_APPLY_C_NAMESPACE(register_stdnxs_factory)()
{
  NC::FactImpl::registerFactory(NC::ncmake_unique<NC::NXSFact>());
  NC::DataSources::addRecognisedFileExtensions("nxs");
}
