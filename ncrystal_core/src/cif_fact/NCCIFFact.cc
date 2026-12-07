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

#include "NCrystal/internal/cif_fact/NCCIFFact.hh"
#include "NCrystal/internal/cif/NCCIFToNCMAT.hh"
#include "NCrystal/internal/ncmat/NCLoadNCMAT.hh"
#include "NCrystal/factories/NCFactImpl.hh"
#include "NCrystal/factories/NCDataSources.hh"
#include "NCrystal/internal/utils/NCMsg.hh"

namespace NC = NCrystal;
namespace NCC = NCrystal::CIF;

const NCC::CIFFactVars& NCC::cifFactVars()
{
  static const CIFFactVars vars;
  return vars;
}

NCC::FactoryNCMAT NCC::factoryNCMAT( const FactImpl::InfoRequest& req )
{
  if ( req.getDataType() != "cif" )
    NCRYSTAL_THROW2( BadInput, "Not CIF data: \"" << req.dataSourceName()
                     << "\" (data type \"" << req.getDataType() << "\")" );
  const auto cfg = cifFactVars().loadCfgOfRequest( req );
  const auto doc = Document::parse( req.textDataSP(), CIFParseLenient::YES );
  auto spec = loadCrystal( doc, cfg );
  FactoryNCMAT res;
  res.text = writeNCMAT( spec, cfg );
  res.warnings = std::move( spec.warnings );
  return res;
}

namespace NCRYSTAL_NAMESPACE {
  namespace {

    class CIFFactory final : public FactImpl::InfoFactory {
    public:
      const char * name() const noexcept final { return "stdcif"; }

      Priority query( const FactImpl::InfoRequest& req ) const final
      {
        return ( req.getDataType() == "cif" ? Priority{100}
                 : Priority{Priority::Unable} );
      }

      shared_obj<const Info> produce( const FactImpl::InfoRequest& req )
        const final
      {
        auto r = CIF::factoryNCMAT( req );
        for ( auto& w : r.warnings )
          NCRYSTAL_WARN( w );
        TextData td( RawStrData( std::move( r.text ) ),
                     TextData::DataType{ "ncmat" }, req.dataSourceName() );
        return makeSO<const Info>( loadNCMAT( td, req ) );
      }

      std::string cfgVarPrefix() const final { return "cif"; }
      FactCfg::VarDefList cfgVarDefs() const final
      {
        return CIF::cifFactVars().defs();
      }
    };

  }
}

//Function enabling the factory (forward declared elsewhere or dynamically
//invoked, hence the C-mangling, so its name should not be changed just here):

extern "C" void NCRYSTAL_APPLY_C_NAMESPACE(register_stdcif_factory)()
{
  NC::FactImpl::registerFactory( NC::ncmake_unique<NC::CIFFactory>() );
  NC::DataSources::addRecognisedFileExtensions("cif");
}
