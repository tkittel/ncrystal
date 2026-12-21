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

#include "NCScatCompsQuery.hh"
#include "NCrystal/factories/NCMatCfg.hh"
#include "NCrystal/factories/NCFactImpl.hh"
#include "NCrystal/interfaces/NCProcImpl.hh"
#include "NCrystal/interfaces/NCInfo.hh"
#include "NCrystal/internal/utils/NCMath.hh"
#include "NCrystal/internal/utils/NCString.hh"

namespace NC = NCrystal;

namespace NCRYSTAL_NAMESPACE {
  namespace ScatCompsQuery {
    namespace {

      using ProcPtr = shared_obj<const ProcImpl::Process>;

      constexpr std::array<const char*,4> comp_types
        = {{ "coh_elas", "incoh_elas", "inelas", "sans" }};

      //Lowest vdoslux value of any phase:
      int minVDOSLux( const MatCfg& cfg )
      {
        if ( !cfg.isMultiPhase() )
          return cfg.get_vdoslux();
        int res = std::numeric_limits<int>::max();
        for ( auto& ph : cfg.phases() )
          res = std::min( res, minVDOSLux( ph.second ) );
        return res;
      }

      MatCfg modified( const MatCfg& cfg, const std::string& pars )
      {
        MatCfg res( cfg );
        res.applyStrCfg( pars );
        return res;
      }

      //Scatter process, first probed with the cheaper vdoslux value
      //probe_vdoslux. If the VDOS expansion fails for that value, the vdoslux
      //of cfg is used. This is not a great solution, but in the absence of
      //deeper changes to NCrystal processes, it is a reasonable compromise:
      ProcPtr createScatterProbed( const MatCfg& cfg, int probe_vdoslux )
      {
        try {
          return FactImpl::createScatter
            ( modified( cfg, "vdoslux=" + std::to_string( probe_vdoslux ) ) );
        } catch ( const Error::CalcError& e ) {
          if ( !StrView( e.what() ).startswith( "VDOS expansion would require" ) )
            throw;
        }
        return FactImpl::createScatter( cfg );
      }

      double xsIsotropic( const ProcPtr& p, double ekin )
      {
        CachePtr cp;
        return p->crossSectionIsotropic( cp, NeutronEnergy{ ekin } ).dbl();
      }
    }
  }
}

void NC::ScatCompsQuery::scatComps( std::ostream& os,
                                    const std::vector<StrView>& args )
{
  const bool nargs_ok = ( args.size() == 2 || args.size() == 4 );
  const bool detect = nargs_ok && args.front() == "detect";
  const bool check = nargs_ok && args.front() == "check";
  if ( !detect && !check )
    NCRYSTAL_THROW( BadInput, "Invalid scatcomps query (usage:"
                    " [\"util\",\"scatcomps\",MODE,CFGSTR] or"
                    " [\"util\",\"scatcomps\",MODE,CFGSTR,TEXTDATA,DATATYPE]"
                    " with MODE \"detect\" or \"check\")" );

  //Raw data is only loaded once, so all objects share its TextData:
  const MatCfg cfg = ( args.size() == 2
                       ? MatCfg( args.at(1).to_string() )
                       : MatCfg::createFromRawData( args.at(2).to_string(),
                                                    args.at(1).to_string(),
                                                    args.at(3).to_string() ) );

  //The Info and all processes are kept alive until the end, so when creating
  //the components, the factories can reuse what was already created for the
  //total (very likely, but not guaranteed, e.g. due to merged processes). For
  //"detect", the inelastic parts are probed with a cheaper vdoslux:
  const auto info = FactImpl::createInfo( cfg );
  const int probe_vdoslux = ( detect ? std::min( minVDOSLux( cfg ), 2 ) : 0 );
  auto create = [&cfg,detect,probe_vdoslux]( const char * comp )
  {
    const MatCfg c = ( comp ? modified( cfg, std::string("comp=") + comp ) : cfg );
    if ( detect && ( !comp || StrView( comp ) == "inelas" ) )
      return createScatterProbed( c, probe_vdoslux );
    return FactImpl::createScatter( c );
  };
  const auto total = create( nullptr );
  std::vector<ProcPtr> parts;
  std::vector<StrView> present;
  for ( auto ct : comp_types ) {
    parts.push_back( create( ct ) );
    if ( !parts.back()->isNull() )
      present.emplace_back( ct );
  }

  if ( detect ) {
    streamJSON( os, present );
    return;
  }

  if ( total->isOriented() )
    NCRYSTAL_THROW( BadInput, "The scatcomps query with MODE \"check\" does"
                    " not support oriented materials" );
  const std::array<double,4> ekin = {{ 0.001, 0.0253, 0.1, 1.0 }};
  VectD xs_total, xs_sum;
  bool ok = true;
  for ( auto e : ekin ) {
    const double t = xsIsotropic( total, e );
    double s = 0.0;
    for ( auto& p : parts )
      s += xsIsotropic( p, e );
    xs_total.push_back( t );
    xs_sum.push_back( s );
    if ( !( ncabs( s - t ) <= 1e-5 * t + 1e-9 ) )
      ok = false;
  }
  streamJSONDictEntry( os, "comps", present, JSONDictPos::FIRST );
  streamJSONDictEntry( os, "ekin", ekin );
  streamJSONDictEntry( os, "total", xs_total );
  streamJSONDictEntry( os, "sum", xs_sum );
  streamJSONDictEntry( os, "ok", ok, JSONDictPos::LAST );
}
