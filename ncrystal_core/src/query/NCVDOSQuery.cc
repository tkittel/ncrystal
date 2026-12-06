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

#include "NCrystal/factories/NCMatCfg.hh"
#include "NCrystal/factories/NCFactImpl.hh"
#include "NCrystal/internal/vdos/NCVDOSGn.hh"
#include "NCrystal/internal/vdos/NCVDOSToScatKnl.hh"
#include "NCrystal/internal/vdos/NCVDOSEval.hh"
#include "NCrystal/internal/vdos/NCVDOSExpand.hh"
#include "NCrystal/internal/dyninfoutils/NCDynInfoUtils.hh"
#include "NCrystal/internal/utils/NCMsg.hh"
#include "NCrystal/internal/vdos/NCVDOSKnlGrid.hh"
#include "NCrystal/internal/vdos/NCVDOSAniso.hh"
#include "NCrystal/internal/sab/NCSABUtils.hh"
#include "NCVDOSQuery.hh"
namespace NC = NCrystal;

namespace NCRYSTAL_NAMESPACE {
  namespace VDOS {
    namespace {

      using VDOSLux = VDOS::VDOSLux;

      struct FlexVDOS final : private MoveOnly {
        //Info:
        VDOSLux vdoslux;
        bool is_vdosdebye = false;
        std::string cfgstr;
        std::string atomlbl;
        const VDOSData* vdosData() const
        {
          return is_vdosdebye ? &guard_vdosData.value() : vdosData_infoOwned;
        }
        //Internals:
        std::shared_ptr<const Info> guard_info;
        const VDOSData* vdosData_infoOwned = nullptr;
        Optional<VDOSData> guard_vdosData;
      };

      FlexVDOS loadVDOS( const std::string& cfgstr,
                         const std::string& requested_lbl = "" )
      {
        MatCfg matcfg( cfgstr );
        FlexVDOS res;
        res.guard_info = FactImpl::createInfo( matcfg );
        const auto& info = *res.guard_info;
        if ( !info.isSinglePhase() )
          NCRYSTAL_THROW(BadInput,"Single phase material required");
        res.cfgstr = matcfg.toStrCfg();
        res.vdoslux = VDOSLux(matcfg.get_vdoslux()).expansionLux();
        bool found = false;
        for ( auto& di : info.getDynamicInfoList() ) {
          const std::string& lbl = info.displayLabel(di->atom().index);
          if ( !requested_lbl.empty() && requested_lbl != lbl )
            continue;
          bool this_is_vdosdebye = false;
          bool have_vdos = false;
          const VDOSData* vdosData_infoOwned = nullptr;
          auto divdos = dynamic_cast<const DI_VDOS*>(di.get());
          if ( divdos ) {
            vdosData_infoOwned = &divdos->vdosData();
            have_vdos = true;
         } else {
            this_is_vdosdebye = true;
            auto divdosdebye = dynamic_cast<const DI_VDOSDebye*>(di.get());
            if ( divdosdebye ) {
              res.guard_vdosData
                = DynInfoUtils::createVDOSDebye(
                    divdosdebye->debyeTemperature(),
                    divdosdebye->temperature(),
                    divdosdebye->atomData().scatteringXS(),
                    divdosdebye->atomData().averageMassAMU() );
              have_vdos = true;
            }
          }
          if (!have_vdos) {
            if ( lbl == requested_lbl )
              NCRYSTAL_THROW(BadInput,"Requested label is present but does"
                             " not have VDOS data");
            continue;
          }
          if ( found )
            NCRYSTAL_THROW(BadInput,"Multiple dyninfos with VDOS data present"
                           " and label not provided");
          found = true;
          res.is_vdosdebye = this_is_vdosdebye;
          res.vdosData_infoOwned = vdosData_infoOwned;
          res.atomlbl = lbl;
        }
        if ( !found ) {
          if ( !requested_lbl.empty() ) {
            NCRYSTAL_THROW2(BadInput,"Could not find VDOS data with label \""
                            <<requested_lbl
                            <<"\" (wrong label or not a dyninfo with VDOS)");
          } else {
            NCRYSTAL_THROW(BadInput,"Could not find any VDOS data in input");
          }

        }
        nc_assert_always( res.vdosData() != nullptr );
        return res;
      }

      void query_impl_expand( std::ostream& os,
                              const std::string& cfgstr,
                              const std::string& requested_lbl )
      {
        auto vdos = loadVDOS( cfgstr, requested_lbl );
        const Optional<NeutronEnergy> targetEmax;//fixme: allow as param?

        auto gnexpn = VDOS::expandVDOSToGnFcts( *vdos.vdosData(),
                                                vdos.vdoslux,
                                                targetEmax );

        auto refE0ABGrid = VDOS::setupE0ABGrid( gnexpn, 100000 );

        auto combinedGnFct = VDOS::getCombinedGnFct( gnexpn );

        const auto& cfg = gnexpn.cfg;
        auto abgrid
          = VDOS::determineAlphaBetaGridFromGn( gnexpn, cfg.grid_nalpha,
                                                cfg.grid_nbeta,
                                                cfg.grid_max_alpha_ratio );

        //fixme make complete:
        os << "{\"input\":{\"cfgstr\":";
        streamJSON(os,vdos.cfgstr);
        os << ",\"lbl\":";
        streamJSON(os,vdos.atomlbl);
        os << ",\"vdoslux\":";
        streamJSON(os,vdos.vdoslux.raw());
        os << ",\"emax\":";
        streamJSON(os,targetEmax);
        os << "},\"output\":{\"alpha2x\":";
        streamJSON(os,gnexpn.alpha2x);
        os << ",\"emax\":";
        streamJSON(os,gnexpn.suggestedEmax);
        os << ",\"alphaRange\":";
        streamJSON(os,gnexpn.sabRange.xRange());
        os << ",\"betaRange\":";
        streamJSON(os,gnexpn.sabRange.yRange());
        os << ",\"kT\":";
        const double kT = gnexpn.Gn.kT();
        streamJSON(os,kT);
        os << ",\"alphaGrid\":";
        streamJSONHugeDblVect(os,std::move(abgrid.first));
        os << ",\"betaGrid\":";
        streamJSONHugeDblVect(os,std::move(abgrid.second));
        os << ",\"refE0ABGrid\":[";
        streamJSONHugeDblVect(os,std::move(refE0ABGrid.first));
        os <<',';
        streamJSONHugeDblVect(os,std::move(refE0ABGrid.second));
        os << "],\"combinedGnFct\":[";
        streamJSONHugeDblVect(os,std::move(combinedGnFct.first));
        os <<',';
        streamJSONHugeDblVect(os,std::move(combinedGnFct.second));
        os << "],\"Gn\":[";
        const auto& Gn = gnexpn.Gn;
        for ( auto nm1 : ncrange( Gn.maxOrder().value() ) ) {
          const auto n = VDOS::VDOSGn::Order{nm1 + 1};
          if ( nm1 )
            os << ',';
          os << "{\"n\":";
          streamJSON(os,n.value());
          os << ",\"energy_range\":";
          PairDD range( Gn.eRange(n) );
          streamJSON(os,range);
          // range.first /= kT;
          // range.second /= kT;
          // os << ",\"beta_range\":";
          //streamJSON(os,range);
          os << ",\"values\":";
          streamJSONHugeDblVect(os,VectD(Gn.getRawSpectrum(n)));
          os << '}';
        }
        os << "]}}";
      }
    }
  }
}

namespace NCRYSTAL_NAMESPACE {
  namespace VDOS {
    namespace {
      VectD parseCommaSepDbls( StrView sv )
      {
        VectD res;
        for ( auto& e : sv.split<16>(',') )
          res.push_back( str2dbl( e, "Invalid number in VDOS JSON query" ) );
        return res;
      }

      unsigned parseOrder( StrView sv )
      {
        const auto v = str2uint64( sv, "Invalid phonon order in VDOS JSON query" );
        if ( v > std::numeric_limits<unsigned>::max() )
          NCRYSTAL_THROW2( BadInput, "Phonon order too large: " << sv );
        return static_cast<unsigned>( v );
      }

      //Ranges like "2-5:0.5;7-:0" (empty: no scaling):
      PhononOrderScaling parseOrderScaling( StrView sv )
      {
        std::vector<PhononOrderScaling::Range> v;
        for ( auto& e : sv.trimmed().split<4>(';') ) {
          if ( e.trimmed().empty() )
            continue;
          auto bad = [&e]()
          {
            NCRYSTAL_THROW2( BadInput, "Invalid phonon order range in VDOS"
                             " JSON query: \"" << e << "\" (expected format"
                             " LOW-HIGH:FACTOR or LOW-:FACTOR)" );
          };
          const auto parts = e.split<2>(':');
          if ( parts.size() != 2 )
            bad();
          const auto bounds = parts.front().split<2>('-');
          if ( bounds.size() != 2 )
            bad();
          PhononOrderScaling::Range r;
          r.low = parseOrder( bounds.front() );
          if ( !bounds.back().trimmed().empty() )
            r.high = parseOrder( bounds.back() );
          r.factor = str2dbl( parts.back(), "Invalid scale factor in VDOS"
                              " JSON query" );
          v.push_back( r );
        }
        return PhononOrderScaling( std::move( v ) );
      }

      //Shapes like "2:1,1,3;1:0.7,1,1.3" (empty: isotropic):
      Optional<DisplacementShapesPtr> parseShapes( StrView sv )
      {
        std::vector<DisplacementShapes::Entry> v;
        for ( auto& e : sv.trimmed().split<4>(';') ) {
          if ( e.trimmed().empty() )
            continue;
          const auto parts = e.split<2>(':');
          const VectD l = ( parts.size() == 2 ? parseCommaSepDbls( parts.back() )
                            : VectD() );
          if ( l.size() != 3 )
            NCRYSTAL_THROW2( BadInput, "Invalid displacement shape in VDOS JSON"
                             " query: \"" << e << "\" (expected format"
                             " WEIGHT:L1,L2,L3)" );
          //(eigenvalues in any order and scale)
          UijEigenvalues ev{ l[0], l[1], l[2] };
          std::sort( ev.begin(), ev.end() );
          v.push_back( { str2dbl( parts.front(), "Invalid shape weight in VDOS"
                                  " JSON query" ), ev.toShape() } );
        }
        if ( v.empty() )
          return NullOpt;
        DisplacementShapes shapes( std::move( v ) );
        if ( shapes.isotropic() )
          return NullOpt;
        return getCachedDisplacementShapes( std::move( shapes ) );
      }

      void query_impl_kernel( std::ostream& os, StrView s_egrid,
                              StrView s_density, StrView s_xs, StrView s_mass,
                              StrView s_temp, StrView s_lux, StrView s_emax,
                              StrView s_orders, StrView s_shapes )
      {
        const char * errmsg = "Invalid number in VDOS JSON query";
        auto vdosdata = createVDOSDataFromRaw( parseCommaSepDbls( s_egrid ),
                                               parseCommaSepDbls( s_density ),
                                               Temperature{ str2dbl( s_temp, errmsg ) },
                                               SigmaBound{ str2dbl( s_xs, errmsg ) },
                                               AtomMass{ str2dbl( s_mass, errmsg ) } );
        const VDOSLux lux( str2int( s_lux, "Invalid vdoslux in VDOS JSON query" ) );
        const double emax = str2dbl( s_emax, errmsg );
        if ( !std::isfinite( emax ) || emax < 0.0 )
          NCRYSTAL_THROW2( BadInput, "Invalid target Emax in VDOS JSON query: "
                           << s_emax );
        Optional<NeutronEnergy> targetEmax;
        if ( emax != 0.0 )
          targetEmax = NeutronEnergy{ emax };
        const auto scaling = parseOrderScaling( s_orders );
        ScaleGnContributionFct scaleFct;
        if ( !scaling.isTrivial() )
          scaleFct = [&scaling]( unsigned n ) { return scaling.factor( n ); };
        auto sabdata = SAB::transformKernelToStdFormat
          ( createScatteringKernel( vdosdata, lux, targetEmax, scaleFct,
                                    parseShapes( s_shapes ) ) );
        os << "{\"alpha\":";
        streamJSON( os, sabdata.alphaGrid() );
        os << ",\"beta\":";
        streamJSON( os, sabdata.betaGrid() );
        os << ",\"sab\":";
        streamJSON( os, sabdata.sab() );
        //Unknown how far the kernel can be used when orders are scaled:
        os << ",\"suggested_emax\":";
        if ( scaling.isTrivial() )
          streamJSON( os, sabdata.suggestedEmax() );
        else
          os << "null";
        os << '}';
      }
    }
  }
}

void NC::VDOS::JSONQuery( std::ostream& os, const Query& query )
{
  auto invalid = [&query](const char * reason){
    std::ostringstream ss;
    ss << "Invalid VDOS JSON query: ";
    streamJSON( ss, query );//trick: using streamJSON for easy format.
    if ( reason )
      ss<< " ("<<reason<<')';
    NCRYSTAL_THROW( BadInput, ss.str() );
  };
  constexpr auto sv_vdos = StrView::make("vdos");
  if ( query.size() < 2 || query.front() != sv_vdos ) {
    invalid(nullptr);
    return;
  }
  //shift off the "vdos" and key entries:
  const auto& key = query.at(1).trimmed();
  auto arg = [&query]( std::size_t i ) { return query.at(i+2); };
  auto argstr = [&arg]( std::size_t i ) { return arg(i).to_string(); };
  const std::size_t nargs = static_cast<std::size_t>(query.size()-2);

  constexpr auto sv_list = StrView::make("list");
  constexpr auto sv_expand = StrView::make("expand");
  constexpr auto sv_kernel = StrView::make("kernel");

  constexpr auto sv_standardise = StrView::make("standardise");
  if ( key == sv_standardise ) {
    //Brings a VDOS to the standard form of
    //VDOSEval::checkAndStandardiseInput:
    constexpr auto sv_require = StrView::make("require");
    constexpr auto sv_append = StrView::make("append");
    const auto mode = ( nargs == 3 ? arg(0).trimmed() : StrView() );
    if ( mode != sv_require && mode != sv_append )
      invalid("correct usage: [\"vdos\",\"standardise\",FINALZERO,EGRID,"
              "DENSITY] (FINALZERO is \"require\" or \"append\", EGRID and"
              " DENSITY comma-separated numbers)");
    VectD egrid = parseCommaSepDbls( arg(1) );
    VectD density = parseCommaSepDbls( arg(2) );
    VDOSEval::checkAndStandardiseInput( egrid, density,
                                        ( mode == sv_require
                                          ? VDOSEval::FinalZero::Require
                                          : VDOSEval::FinalZero::Append ) );
    os << "{\"egrid\":";
    streamJSON( os, egrid );
    os << ",\"density\":";
    streamJSON( os, density );
    os << '}';
  } else if ( key == sv_expand ) {
    if ( nargs<1||nargs>3 )
      invalid("correct usage: [\"vdos\",\"expand\","
              "MATCFGSTR,ATOMDISPLAYLABEL]"
              " (ATOMDISPLAYLABEL can be left out or as an empty string for"
              " monoatomic materials)");
    std::string lbl;
    if ( nargs >= 2 )
      lbl = arg(1).trimmed().to_string();
    query_impl_expand( os, argstr(0), lbl );

  } else if ( key == sv_kernel ) {
    //Scattering kernel from a raw VDOS curve:
    if ( nargs != 9 )
      invalid("correct usage: [\"vdos\",\"kernel\",EGRID,DENSITY,SCATXS,"
              "MASS,TEMP,VDOSLUX,TARGETEMAX,ORDERSCALING,SHAPES] (EGRID and"
              " DENSITY comma-separated numbers, TARGETEMAX 0 for the default,"
              " ORDERSCALING like \"2-5:0.5;7-:0\" and SHAPES like"
              " \"2:1,1,3;1:0.7,1,1.3\", both possibly empty)");
    query_impl_kernel( os, arg(0), arg(1), arg(2), arg(3), arg(4), arg(5),
                       arg(6), arg(7), arg(8) );
  } else if ( key == sv_list ) {
    if ( nargs != 0 )
      invalid("no arguments should come after: [\"vdos\",\"list\"]");
    streamJSON( os, std::array<StrView,3>{ sv_expand, sv_kernel,
                                           sv_standardise } );
  } else {
    invalid(nullptr);
  }
}
