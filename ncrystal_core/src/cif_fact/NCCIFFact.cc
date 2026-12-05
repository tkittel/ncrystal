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
  const auto& v = cifFactVars();
  //Normalised values (or none), referred to by the raw values:
  Optional<std::string> s[11] = {
    v.permissive.getStr( req ), v.spacegroup.getStr( req ),
    v.refiner.getStr( req ), v.tol_symprec.getStr( req ),
    v.tol_uij.getStr( req ), v.tol_occu.getStr( req ),
    v.nomerge.getStr( req ), v.remap.getStr( req ),
    v.uisotemp.getStr( req ), v.fallbackdt.getStr( req ),
    v.atomdata.getStr( req ) };
  auto sv = [&s]( std::size_t i )
  {
    return s[i].has_value() ? StrView( s[i].value() ) : StrView();
  };
  CIFFactVars::RawValues rv;
  rv.permissive = sv(0);
  rv.spacegroup = sv(1);
  rv.refiner = sv(2);
  rv.tol_symprec = sv(3);
  rv.tol_uij = sv(4);
  rv.tol_occu = sv(5);
  rv.nomerge = sv(6);
  rv.remap = sv(7);
  rv.uisotemp = sv(8);
  rv.fallbackdt = sv(9);
  rv.atomdata = sv(10);
  const auto cfg = v.loadCfg( rv );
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
        NCMATCfgVars cv;
        cv.temp = req.get_temp();
        cv.dcutoff = req.get_dcutoff();
        cv.dcutoffup = req.get_dcutoffup();
        cv.strain = req.get_strain();
        cv.atomdb = req.get_atomdb_parsed();
        cv.dataSourceName = req.dataSourceName();
        cv.originalInfoRequest = &req;
        return makeSO<const Info>( loadNCMAT( td, std::move( cv ) ) );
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
