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
#include "NCrystal/internal/dyninfoutils/NCVDOSDebyeAniso.hh"
#include "NCrystal/internal/dyninfoutils/NCDynInfoUtils.hh"
#include "NCrystal/internal/vdos/NCVDOSEval.hh"
#include "NCQueryImpl.hh"
#include "NCrystal/interfaces/NCInfo.hh"
#include "NCrystal/internal/sgsym/NCSpaceGroup.hh"
#include "NCrystal/internal/utils/NCString.hh"
#include "NCrystal/internal/cfgutils/NCCfgManip.hh"
#include "NCrystal/factories/NCMatCfg.hh"
#include "NCrystal/factories/NCFact.hh"
#include "NCrystal/factories/NCFactImpl.hh"
#include "NCrystal/interfaces/NCProcImpl.hh"
#include "NCrystal/interfaces/NCRNG.hh"
#include "NCrystal/internal/atomdb/NCAtomDB.hh"
#include "NCrystal/internal/extd_utils/NCPlaneProvider.hh"
#include "NCrystal/dump/NCDump.hh"
#include <functional>
#include <map>

namespace NC = NCrystal;

namespace NCRYSTAL_NAMESPACE {
  namespace {
    void queryimpl_structure( std::ostream& os, const Info& info )
    {
      if ( !info.hasStructureInfo() ) {
        os << "null";
        return;
      }
      const StructureInfo& si = info.getStructureInfo();
      streamJSONDictEntry( os, "spacegroup", si.spacegroup,
                           JSONDictPos::FIRST );
      if ( si.spacegroup_setting.has_value() ) {
        const SpaceGroup setting( si.spacegroup_setting.value() );
        streamJSONDictEntry( os, "spacegroup_setting", setting.toString() );
      } else {
        streamJSONDictEntry( os, "spacegroup_setting", json_null_t{} );
      }
      streamJSONDictEntry( os, "a", si.lattice_a );
      streamJSONDictEntry( os, "b", si.lattice_b );
      streamJSONDictEntry( os, "c", si.lattice_c );
      streamJSONDictEntry( os, "alpha", si.alpha );
      streamJSONDictEntry( os, "beta", si.beta );
      streamJSONDictEntry( os, "gamma", si.gamma );
      streamJSONDictEntry( os, "volume", si.volume );
      streamJSONDictEntry( os, "n_positions", si.n_positions );
      streamJSONDictEntry( os, "n_atoms_average", si.n_atoms_average,
                           JSONDictPos::LAST );
    }

    void queryimpl_sites( std::ostream& os, const Info& info )
    {
      //["sites"]: per AtomInfo (in order), the crystallographic sites as a
      //list of {position,multiplicity,uij,uij_eigenvalues} dicts (uij and
      //uij_eigenvalues null if not available), or null if unknown:
      if ( !info.hasAtomInfo() ) {
        os << "null";
        return;
      }
      os << '[';
      bool first_ai = true;
      for ( auto& ai : info.getAtomInfos() ) {
        if ( !first_ai )
          os << ',';
        first_ai = false;
        if ( ai.sites().empty() ) {
          os << "null";
          continue;
        }
        os << '[';
        bool first = true;
        for ( auto& site : ai.sites() ) {
          if ( !first )
            os << ',';
          first = false;
          os << "{\"position\":[";
          streamJSON( os, site.position[0] );
          os << ',';
          streamJSON( os, site.position[1] );
          os << ',';
          streamJSON( os, site.position[2] );
          os << "],\"multiplicity\":" << site.multiplicity << ",\"uij\":";
          streamJSON( os, site.uij );
          os << ",\"uij_eigenvalues\":";
          streamJSON( os, site.uijEigenvalues );
          os << '}';
        }
        os << ']';
      }
      os << ']';
    }
  }
}

namespace NCRYSTAL_NAMESPACE {
  namespace {
    void queryimpl_debyeaxes( std::ostream& os, const Info& info )
    {
      //["debyeaxes"]: the axes (see createDebyeAxes in NCVDOSDebyeAniso.hh) of
      //the VDOSDebye entries with anisotropic displacements, as a dict from
      //the atom index to a list of [weight,TDebye]:
      os << '{';
      bool first = true;
      if ( info.hasDynamicInfo() ) {
        for ( auto& di : info.getDynamicInfoList() ) {
          auto dd = dynamic_cast<const DI_VDOSDebye*>( di.get() );
          const AtomInfo* ai = dd ? dd->correspondingAtomInfo() : nullptr;
          if ( !ai )
            continue;
          const auto shapes = VDOS::extractDisplacementShapes( *ai );
          if ( !shapes.has_value() )
            continue;
          if ( !first )
            os << ',';
          first = false;
          os << '"' << dd->atom().index.get() << "\":[";
          bool first_axis = true;
          const auto axes
            = DynInfoUtils::createDebyeAxes( dd->debyeTemperature(),
                                             dd->temperature(),
                                             dd->atomData().averageMassAMU(),
                                             shapes.value() );
          for ( auto& a : axes ) {
            if ( !first_axis )
              os << ',';
            first_axis = false;
            os << '[';
            streamJSON( os, a.weight );
            os << ',';
            streamJSON( os, a.debyeTemperature.dbl() );
            os << ']';
          }
          os << ']';
        }
      }
      os << '}';
    }
  }
}

namespace NCRYSTAL_NAMESPACE {
  namespace {
    void queryimpl_kernel( std::ostream& os, const Info& info,
                           const Query& query )
    {
      //["kernel",IDX,VDOSLUX,EMAX,ORDERS]: the kernel of entry IDX of the
      //dynamic info list, as used in scattering (see
      //DynInfoUtils::extractSABDataFromDynInfo), with VDOSLUX empty for that
      //of the cfg data of the Info, EMAX the maximum energy (0: none) and
      //ORDERS phonon order scale factors (see VDOS::PhononOrderScaling). The
      //suggested_emax is null if ORDERS is not empty, teff is the effective
      //temperature used with the kernel, and egrid the energy grid of the
      //entry (empty if none):
      if ( query.size() != 5 )
        NCRYSTAL_THROW(BadInput, "Invalid Info JSON query (\"kernel\" needs"
                       " 4 arguments)");
      const auto idx = str2uint64( query.at(1), "Invalid dynamic info index"
                                   " in Info JSON query" );
      if ( !info.hasDynamicInfo()
           || !( idx < info.getDynamicInfoList().size() ) )
        NCRYSTAL_THROW(BadInput,"Invalid dynamic info index in Info JSON"
                       " query");
      auto di = dynamic_cast<const DI_ScatKnl*>
        ( info.getDynamicInfoList().at( static_cast<std::size_t>( idx ) ).get() );
      if ( !di )
        NCRYSTAL_THROW(BadInput,"Dynamic info entry has no kernel");
      if ( !query.at(2).trimmed().empty()
           && dynamic_cast<const DI_ScatKnlDirect*>( di ) )
        NCRYSTAL_THROW(BadInput,"Info JSON query \"kernel\" can not use"
                       " VDOSLUX for a dynamic info entry with a direct"
                       " kernel");
      DynInfoUtils::KernelOptions opts;
      opts.vdoslux = VDOS::VDOSLux( query.at(2).trimmed().empty()
                                    ? Cfg::CfgManip::get_vdoslux
                                    ( info.getCfgData() )
                                    : str2int( query.at(2), "Invalid vdoslux"
                                               " in Info JSON query" ) );
      const double emax = str2dbl( query.at(3), "Invalid maximum energy in"
                                   " Info JSON query" );
      if ( !std::isfinite( emax ) || emax < 0.0 )
        NCRYSTAL_THROW2( BadInput, "Invalid maximum energy in Info JSON query: "
                         << query.at(3) );
      if ( emax != 0.0 )
        opts.emax = NeutronEnergy{ emax };
      opts.orderScaling = VDOS::PhononOrderScaling( query.at(4).to_string() );
      const auto egrid = di->energyGrid();
      const VectD noegrid;
      QueryImpl::streamKernelJSON
        ( os, DynInfoUtils::extractSABDataFromDynInfo( di, opts ),
          opts.orderScaling.isTrivial(),
          di->effectiveTemperature(),
          egrid ? egrid.get() : &noegrid );
    }
  }
}

namespace NCRYSTAL_NAMESPACE {
  namespace {
    void queryimpl_basic( std::ostream& os, const Info& info )
    {
      //["basic"]: phases (null for single-phase, else the volume fractions),
      //density (g/cm^3), numberdensity (atoms/Aa^3), uid, uid_underlying:
      os << "{\"phases\":";
      if ( info.isSinglePhase() ) {
        os << "null";
      } else {
        VectD fr;
        for ( auto& ph : info.getPhases() )
          fr.push_back( ph.first );
        streamJSON( os, fr );
      }
      streamJSONDictEntry( os, "density", info.getDensity() );
      streamJSONDictEntry( os, "numberdensity", info.getNumberDensity() );
      streamJSONDictEntry( os, "uid", info.getUniqueID().value );
      streamJSONDictEntry( os, "uid_underlying",
                           info.detail_getUnderlyingUniqueID().value,
                           JSONDictPos::LAST );
    }

    const char * stateOfMatterName( Info::StateOfMatter som )
    {
      switch ( som ) {
      case Info::StateOfMatter::Unknown: return "unknown";
      case Info::StateOfMatter::Solid: return "solid";
      case Info::StateOfMatter::Gas: return "gas";
      case Info::StateOfMatter::Liquid: return "liquid";
      }
      nc_assert_always(false);
      return nullptr;
    }

    void queryimpl_bulk( std::ostream& os, const Info& info )
    {
      //["bulk"]: stateofmatter, temperature (K, null if unavailable), sld
      //(1e-6/Aa^2), xsect_absorption (barn at 2200m/s) and xsect_free (barn):
      streamJSONDictEntry( os, "stateofmatter",
                           stateOfMatterName( info.stateOfMatter() ),
                           JSONDictPos::FIRST );
      if ( info.hasTemperature() )
        streamJSONDictEntry( os, "temperature", info.getTemperature() );
      else
        streamJSONDictEntry( os, "temperature", json_null_t{} );
      streamJSONDictEntry( os, "sld", info.getSLD() );
      streamJSONDictEntry( os, "xsect_absorption", info.getXSectAbsorption() );
      streamJSONDictEntry( os, "xsect_free", info.getXSectFree(),
                           JSONDictPos::LAST );
    }
  }
}

namespace NCRYSTAL_NAMESPACE {
  namespace {
    void streamAtomDataFields( std::ostream& os, const AtomData& ad )
    {
      //Opening brace and the fields mass (amu), cohsl_fm (fm), cohxs, incxs and
      //absxs (barn), z and a (0 if not well defined) and description:
      streamJSONDictEntry( os, "mass", ad.averageMassAMU(), JSONDictPos::FIRST );
      streamJSONDictEntry( os, "cohsl_fm", ad.coherentScatLenFM() );
      streamJSONDictEntry( os, "cohxs", ad.coherentXS() );
      streamJSONDictEntry( os, "incxs", ad.incoherentXS() );
      streamJSONDictEntry( os, "absxs", ad.captureXS() );
      streamJSONDictEntry( os, "z", ad.isElement() ? ad.Z() : 0u );
      streamJSONDictEntry( os, "a", ad.isSingleIsotope() ? ad.A() : 0u );
      streamJSONDictEntry( os, "description", ad.description(false) );
    }

    void streamAtomDataNested( std::ostream& os, const AtomData& ad )
    {
      //The AtomData fields, with components inline as [[fraction,{...}],...]:
      streamAtomDataFields( os, ad );
      os << ",\"components\":[";
      for ( auto i : ncrange( ad.nComponents() ) ) {
        const auto& c = ad.getComponent( i );
        os << ( i ? ",[" : "[" );
        streamJSON( os, c.fraction );
        os << ',';
        streamAtomDataNested( os, c.data );
        os << ']';
      }
      os << "]}";
    }

    //The distinct AtomData objects of the composition of an Info object and
    //their components (depth-first, in order of first appearance), with the
    //entry of each composition entry and each AtomIndex:
    struct AtomDataTable {
      std::vector<const AtomData*> entries;
      std::map<UniqueIDValue,std::size_t> entryidx;
      std::vector<std::size_t> composition;
      std::vector<std::size_t> byatomidx;
    };

    AtomDataTable buildAtomDataTable( const Info& info )
    {
      AtomDataTable t;
      std::function<std::size_t(const AtomData&)> add
        = [&t,&add]( const AtomData& ad ) -> std::size_t
      {
        auto it = t.entryidx.find( ad.getUniqueID() );
        if ( it != t.entryidx.end() )
          return it->second;
        const std::size_t idx = t.entries.size();
        t.entries.push_back( &ad );
        t.entryidx[ ad.getUniqueID() ] = idx;
        for ( auto i : ncrange( ad.nComponents() ) )
          add( ad.getComponent( i ).data );
        return idx;
      };
      for ( auto& ce : info.getComposition() ) {
        const auto idx = add( ce.atom.data() );
        t.composition.push_back( idx );
        if ( ce.atom.index.isInvalid() )
          continue;
        const auto ai = ce.atom.index.get();
        if ( !( ai < t.byatomidx.size() ) )
          t.byatomidx.resize( ai + 1, t.entries.size() );
        t.byatomidx.at( ai ) = idx;
      }
      return t;
    }

    void queryimpl_composition( std::ostream& os, const Info& info )
    {
      //["composition"]: per composition entry its fraction, its entry in the
      //"atomdatatable" and its atomindex (null for multi-phase objects):
      const auto t = buildAtomDataTable( info );
      const auto& comp = info.getComposition();
      os << '[';
      for ( auto i : ncrange( comp.size() ) ) {
        if ( i )
          os << ',';
        streamJSONDictEntry( os, "fraction", comp.at( i ).fraction,
                             JSONDictPos::FIRST );
        streamJSONDictEntry( os, "atomdataidx", t.composition.at( i ) );
        const auto& ai = comp.at( i ).atom.index;
        if ( ai.isInvalid() )
          streamJSONDictEntry( os, "atomindex", json_null_t{},
                               JSONDictPos::LAST );
        else
          streamJSONDictEntry( os, "atomindex", ai.get(), JSONDictPos::LAST );
      }
      os << ']';
    }

    void queryimpl_atomdatatable( std::ostream& os, const Info& info )
    {
      //["atomdatatable"]: "entries" are the entries of buildAtomDataTable,
      //each with the fields of streamAtomDataFields and componentidxs
      //[[fraction,entryidx],...]. "atomindices" has per AtomIndex its label
      //and entry (empty for multi-phase objects, whose composition has no
      //AtomIndex):
      const auto t = buildAtomDataTable( info );
      const auto& entries = t.entries;
      const auto& entryidx = t.entryidx;
      const auto& byatomidx = t.byatomidx;
      os << "{\"entries\":[";
      for ( auto i : ncrange( entries.size() ) ) {
        const AtomData& ad = *entries.at( i );
        if ( i )
          os << ',';
        streamAtomDataFields( os, ad );
        os << ",\"componentidxs\":[";
        for ( auto ic : ncrange( ad.nComponents() ) ) {
          const auto& c = ad.getComponent( ic );
          os << ( ic ? ",[" : "[" );
          streamJSON( os, c.fraction );
          os << ',' << entryidx.at( c.data->getUniqueID() ) << ']';
        }
        os << "]}";
      }
      os << "],\"atomindices\":[";
      for ( auto ai : ncrange( byatomidx.size() ) ) {
        nc_assert_always( byatomidx.at( ai ) < entries.size() );
        if ( ai )
          os << ',';
        streamJSONDictEntry( os, "label",
                             info.displayLabel( AtomIndex{
                               static_cast<unsigned>( ai ) } ),
                             JSONDictPos::FIRST );
        streamJSONDictEntry( os, "atomdataidx", byatomidx.at( ai ),
                             JSONDictPos::LAST );
      }
      os << "]}";
    }

    void queryimpl_atominfos( std::ostream& os, const Info& info )
    {
      //["atominfos"]: per AtomInfo (in order) its atomindex, npositions (per
      //unit cell), nsites (null if unknown), occupancy, debyetemp (K) and msd
      //(Aa^2) (both null if unavailable), or null if there are no AtomInfo
      //objects:
      if ( !info.hasAtomInfo() ) {
        os << "null";
        return;
      }
      os << '[';
      bool first = true;
      for ( auto& ai : info.getAtomInfos() ) {
        if ( !first )
          os << ',';
        first = false;
        streamJSONDictEntry( os, "atomindex", ai.atom().index.get(),
                             JSONDictPos::FIRST );
        streamJSONDictEntry( os, "npositions", ai.numberOfPositions() );
        if ( ai.sites().empty() )
          streamJSONDictEntry( os, "nsites", json_null_t{} );
        else
          streamJSONDictEntry( os, "nsites", ai.sites().size() );
        streamJSONDictEntry( os, "occupancy", ai.occupancy() );
        streamJSONDictEntry( os, "debyetemp", ai.debyeTemp() );
        streamJSONDictEntry( os, "msd", ai.msd(), JSONDictPos::LAST );
      }
      os << ']';
    }

    void queryimpl_atompositions( std::ostream& os, const Info& info,
                                  const Query& query )
    {
      //["atompositions",IDX]: the unit cell positions of AtomInfo IDX, as a
      //flat (huge) array x0,y0,z0,x1,y1,z1,... of fractional coordinates:
      if ( query.size() != 2 )
        NCRYSTAL_THROW( BadInput, "Invalid Info JSON query (\"atompositions\""
                        " needs 1 argument)" );
      const auto idx = str2uint64( query.at(1), "Invalid AtomInfo index in"
                                   " Info JSON query" );
      if ( !info.hasAtomInfo() || !( idx < info.getAtomInfos().size() ) )
        NCRYSTAL_THROW( BadInput, "Invalid AtomInfo index in Info JSON query" );
      const auto& pos = info.getAtomInfos().at( static_cast<std::size_t>( idx ) )
        .unitCellPositions();
      VectD v;
      v.reserve( 3 * pos.size() );
      for ( auto& p : pos ) {
        v.push_back( p[0] );
        v.push_back( p[1] );
        v.push_back( p[2] );
      }
      streamJSONHugeDblVect( os, std::move( v ) );
    }

    const DynamicInfo& dynInfoFromQuery( const Info& info, const Query& query )
    {
      //Entry query.at(1) of the dynamic info list (query has 2 or 3 parts):
      const auto idx = str2uint64( query.at(1), "Invalid dynamic info index"
                                   " in Info JSON query" );
      if ( !info.hasDynamicInfo()
           || !( idx < info.getDynamicInfoList().size() ) )
        NCRYSTAL_THROW(BadInput,"Invalid dynamic info index in Info JSON"
                       " query");
      return *info.getDynamicInfoList().at( static_cast<std::size_t>( idx ) );
    }

    void queryimpl_dyninfos( std::ostream& os, const Info& info )
    {
      //["dyninfos"]: per dynamic info entry (in order) its atomindex,
      //fraction, temperature (K), teff (effective temperature, K), type (see
      //QueryImpl::dynInfoTypeName) and debyetemp (K, null unless type is
      //"vdosdebye"):
      os << '[';
      bool first = true;
      for ( auto& di : info.getDynamicInfoList() ) {
        if ( !first )
          os << ',';
        first = false;
        streamJSONDictEntry( os, "atomindex", di->atom().index.get(),
                             JSONDictPos::FIRST );
        streamJSONDictEntry( os, "fraction", di->fraction() );
        streamJSONDictEntry( os, "temperature", di->temperature().dbl() );
        streamJSONDictEntry( os, "teff", di->effectiveTemperature().dbl() );
        streamJSONDictEntry( os, "type", QueryImpl::dynInfoTypeName( *di ) );
        auto didebye = dynamic_cast<const DI_VDOSDebye*>( di.get() );
        if ( didebye )
          streamJSONDictEntry( os, "debyetemp",
                               didebye->debyeTemperature().dbl(),
                               JSONDictPos::LAST );
        else
          streamJSONDictEntry( os, "debyetemp", json_null_t{},
                               JSONDictPos::LAST );
      }
      os << ']';
    }

    void queryimpl_vdos( std::ostream& os, const Info& info,
                         const Query& query )
    {
      //["vdos",IDX,"input"|"regularised"]: the VDOS of dynamic info entry IDX
      //(which must be of type "vdos") as {"egrid":...,"density":...} (huge
      //arrays). The "input" VDOS is as given, and the "regularised" one is
      //that used in calculations, with egrid [emin,emax].
      //
      //["vdos",IDX,"analyse",T1,T2,...]: list with streamVDOSAnalysisJSON
      //dicts at each temperature, for entries of type "vdos" or "vdosdebye"
      //(the VDOS of the Debye model):
      if ( query.size() >= 3 && query.at(2) == "analyse" ) {
        if ( query.size() < 4 )
          NCRYSTAL_THROW( BadInput, "Invalid Info JSON query (\"vdos\" with"
                          " \"analyse\" needs at least one temperature)" );
        const auto& dibase = dynInfoFromQuery( info, query );
        auto di_vdos = dynamic_cast<const DI_VDOS*>( &dibase );
        auto di_debye = dynamic_cast<const DI_VDOSDebye*>( &dibase );
        if ( !di_vdos && !di_debye )
          NCRYSTAL_THROW( BadInput, "Dynamic info entry has no VDOS" );
        Optional<VDOSData> debyevd;
        if ( !di_vdos )
          debyevd.emplace( DynInfoUtils::createVDOSDebye
                           ( di_debye->debyeTemperature(),
                             di_debye->temperature(),
                             di_debye->atomData().scatteringXS(),
                             di_debye->atomData().averageMassAMU() ) );
        const VDOS::VDOSEval ve( di_vdos ? di_vdos->vdosData()
                                 : debyevd.value() );
        os << '[';
        for ( auto i : ncrange( std::size_t(3), query.size() ) ) {
          if ( i > 3 )
            os << ',';
          const Temperature t{ str2dbl( query.at(i), "Invalid temperature in"
                                        " Info JSON query" ) };
          QueryImpl::streamVDOSAnalysisJSON( os, ve.cloneWithTemperature( t ) );
        }
        os << ']';
        return;
      }
      if ( query.size() != 3 )
        NCRYSTAL_THROW( BadInput, "Invalid Info JSON query (\"vdos\" needs"
                        " 2 arguments)" );
      auto di = dynamic_cast<const DI_VDOS*>( &dynInfoFromQuery( info,
                                                                 query ) );
      if ( !di )
        NCRYSTAL_THROW( BadInput, "Dynamic info entry has no VDOS" );
      VectD egrid, density;
      if ( query.at(2) == "input" ) {
        egrid = di->vdosOrigEgrid();
        density = di->vdosOrigDensity();
      } else if ( query.at(2) == "regularised" ) {
        const auto& vd = di->vdosData();
        egrid = { vd.vdos_egrid().first, vd.vdos_egrid().second };
        density = vd.vdos_density();
      } else {
        NCRYSTAL_THROW( BadInput, "Invalid Info JSON query (\"vdos\" needs"
                        " \"input\" or \"regularised\")" );
      }
      os << "{\"egrid\":";
      streamJSONHugeDblVect( os, std::move( egrid ) );
      os << ",\"density\":";
      streamJSONHugeDblVect( os, std::move( density ) );
      os << '}';
    }

    std::pair<std::size_t,std::size_t> hklGroupRange( const Info& info, const Query& query,
                          StrView keyname )
    {
      //Groups [first,end) of the HKL list from query arguments FIRST,COUNT
      //(COUNT is clipped at the end of the list):
      const std::size_t n = info.hklList().size();
      const auto first = str2uint64( query.at(1), "Invalid first HKL group"
                                     " in Info JSON query" );
      const auto count = str2uint64( query.at(2), "Invalid HKL group count"
                                     " in Info JSON query" );
      if ( first > n )
        NCRYSTAL_THROW2( BadInput, "Invalid first HKL group in Info JSON query"
                         " \"" << keyname << "\" (there are " << n
                         << " groups)" );
      const auto f = static_cast<std::size_t>( first );
      const std::uint64_t nleft = n - f;
      return { f, f + static_cast<std::size_t>( count < nleft ? count
                                                : nleft ) };
    }

    const char * hklInfoTypeName( HKLInfoType t )
    {
      switch ( t ) {
      case HKLInfoType::SymEqvGroup: return "symeqvgroup";
      case HKLInfoType::ExplicitHKLs: return "explicithkls";
      case HKLInfoType::ExplicitNormals: return "explicitnormals";
      case HKLInfoType::Minimal: return "minimal";
      };
      nc_assert_always(false);
      return "";
    }

    void queryimpl_hklinfo( std::ostream& os, const Info& info )
    {
      //["hklinfo"]: dlower, dupper (Aa) and infotype ("symeqvgroup",
      //"explicithkls", "explicitnormals" or "minimal") of the HKL list, or
      //null if there is no HKL info. Unlike "hkl", this does not generate
      //the list (except to find the infotype when not already known):
      if ( !info.hasHKLInfo() ) {
        os << "null";
        return;
      }
      streamJSONDictEntry( os, "dlower", info.hklDLower(), JSONDictPos::FIRST );
      streamJSONDictEntry( os, "dupper", info.hklDUpper() );
      streamJSONDictEntry( os, "infotype",
                           hklInfoTypeName( info.hklInfoType() ),
                           JSONDictPos::LAST );
    }

    void queryimpl_hkl( std::ostream& os, const Info& info,
                        const Query& query )
    {
      //["hkl",FIRST,COUNT]: ngroups (the length of the HKL list) and groups,
      //a flat (huge) array with h,k,l,multiplicity, dspacing (Aa) and
      //fsquared (barn) of COUNT HKL groups starting at group FIRST (COUNT=0
      //for just ngroups). Null if there is no HKL info:
      if ( query.size() != 3 )
        NCRYSTAL_THROW( BadInput, "Invalid Info JSON query (\"hkl\" needs 2"
                        " arguments)" );
      if ( !info.hasHKLInfo() ) {
        os << "null";
        return;
      }
      const auto& hkllist = info.hklList();
      const auto range = hklGroupRange( info, query, "hkl" );
      streamJSONDictEntry( os, "ngroups", hkllist.size(), JSONDictPos::FIRST );
      VectD v;
      v.reserve( 6 * ( range.second - range.first ) );
      for ( auto i = range.first; i < range.second; ++i ) {
        const auto& e = hkllist[i];
        v.push_back( e.hkl.h );
        v.push_back( e.hkl.k );
        v.push_back( e.hkl.l );
        v.push_back( e.multiplicity );
        v.push_back( e.dspacing );
        v.push_back( e.fsquared );
      }
      os << ",\"groups\":";
      streamJSONHugeDblVect( os, std::move( v ) );
      os << '}';
    }

    void queryimpl_hklindices( std::ostream& os, const Info& info,
                               const Query& query )
    {
      //["hklindices",FIRST,COUNT]: for COUNT HKL groups starting at group
      //FIRST, a flat (huge) array with the h,k,l values of all their planes
      //(multiplicity/2 per group, one of (h,k,l) and (-h,-k,-l)). For the
      //"explicitnormals" HKL info type it has the normals instead, and for
      //"minimal" the query fails:
      if ( query.size() != 3 )
        NCRYSTAL_THROW( BadInput, "Invalid Info JSON query (\"hklindices\""
                        " needs 2 arguments)" );
      if ( !info.hasHKLInfo() )
        NCRYSTAL_THROW( BadInput, "Info JSON query \"hklindices\" used for"
                        " material without HKL info" );
      const auto t = info.hklInfoType();
      if ( t == HKLInfoType::Minimal )
        NCRYSTAL_THROW( BadInput, "Info JSON query \"hklindices\" used for"
                        " material without indices or normals in the HKL"
                        " info" );
      const auto& hkllist = info.hklList();
      const auto range = hklGroupRange( info, query, "hklindices" );
      VectD v;
      if ( t == HKLInfoType::ExplicitNormals ) {
        for ( auto i = range.first; i < range.second; ++i ) {
          for ( auto j : ncrange( hkllist[i].multiplicity / 2 ) ) {
            const auto& n = hkllist.explicitNormal( i, j );
            v.push_back( n[0] );
            v.push_back( n[1] );
            v.push_back( n[2] );
          }
        }
      } else {
        ExpandHKLHelper expander( info );
        for ( auto i = range.first; i < range.second; ++i ) {
          for ( auto& e : expander.expand( hkllist, i ) ) {
            v.push_back( e.h );
            v.push_back( e.k );
            v.push_back( e.l );
          }
        }
      }
      streamJSONHugeDblVect( os, std::move( v ) );
    }

    void queryimpl_customsections( std::ostream& os, const Info& info )
    {
      //["customsections"]: name and number of lines of each custom section
      //(in order), as [[name,nlines],...]:
      os << '[';
      bool first = true;
      for ( auto& sec : info.getAllCustomSections() ) {
        if ( !first )
          os << ',';
        first = false;
        os << '[';
        streamJSON( os, sec.first );
        os << ',' << sec.second.size() << ']';
      }
      os << ']';
    }

    void queryimpl_customsection( std::ostream& os, const Info& info,
                                  const Query& query )
    {
      //["customsection",IDX]: the lines of custom section IDX, each as a list
      //of its (whitespace separated) parts:
      if ( query.size() != 2 )
        NCRYSTAL_THROW( BadInput, "Invalid Info JSON query"
                        " (\"customsection\" needs 1 argument)" );
      const auto& secs = info.getAllCustomSections();
      const auto idx = str2uint64( query.at(1), "Invalid custom section index"
                                   " in Info JSON query" );
      if ( !( idx < secs.size() ) )
        NCRYSTAL_THROW( BadInput, "Invalid custom section index in Info JSON"
                        " query" );
      streamJSON( os, secs.at( static_cast<std::size_t>( idx ) ).second );
    }

    void queryimpl_dump( std::ostream& os, const Info& info,
                         const Query& query )
    {
      //["dump",VERBOSITY]: the text of Info dumps at VERBOSITY 0, 1 or 2:
      if ( query.size() != 2 )
        NCRYSTAL_THROW( BadInput, "Invalid Info JSON query (\"dump\" needs 1"
                        " argument)" );
      const auto v = str2int( query.at(1), "Invalid dump verbosity in Info"
                              " JSON query" );
      if ( v < 0 || v > 2 )
        NCRYSTAL_THROW2( BadInput, "Invalid dump verbosity in Info JSON query"
                         " (must be 0, 1 or 2): " << query.at(1) );
      streamJSON( os, dump_str( info,
                                static_cast<DumpVerbosity>( v ) ) );
    }

    void queryimpl_dspacing( std::ostream& os, const Info& info,
                             const Query& query )
    {
      //["dspacing",H,K,L]: the d-spacing (Aa) of the (H,K,L) plane:
      if ( query.size() != 4 )
        NCRYSTAL_THROW( BadInput, "Invalid Info JSON query (\"dspacing\""
                        " needs 3 arguments)" );
      int hkl[3];
      for ( auto i : ncrange( 3 ) )
        hkl[i] = str2int( query.at( i + 1 ), "Invalid Miller index in Info"
                          " JSON query" );
      streamJSON( os, info.dspacingFromHKL( hkl[0], hkl[1], hkl[2] ) );
    }
  }
  void processAtomDBQuery( std::ostream&, const Query& );
}

void NC::processAtomDBQuery( std::ostream& os, const Query& query )
{
  //["atomdb","atomdata",NAME] or ["atomdb","atomdata",Z,A]: the AtomData of a
  //natural element (A=0) or isotope in the internal database, with the fields
  //of streamAtomDataFields and components inline, or null if not found:
  const auto n = query.size();
  if ( !( n == 3 || n == 4 ) || query.at(1) != "atomdata" )
    NCRYSTAL_THROW( BadInput, "Invalid JSON query (correct usage:"
                    " [\"atomdb\",\"atomdata\",NAME] or"
                    " [\"atomdb\",\"atomdata\",Z,A])" );
  OptionalAtomDataSP ad;
  if ( n == 3 ) {
    ad = AtomDB::getIsotopeOrNatElem( query.at(2).to_string() );
  } else {
    const auto z = str2uint64( query.at(2), "Invalid Z value" );
    const auto a = str2uint64( query.at(3), "Invalid A value" );
    if ( z < 1000 && a < 1000 )
      ad = AtomDB::getIsotopeOrNatElem( static_cast<unsigned>( z ),
                                        static_cast<unsigned>( a ) );
  }
  if ( ad == nullptr )
    os << "null";
  else
    streamAtomDataNested( os, *ad );
}

namespace NCRYSTAL_NAMESPACE {
  namespace {
    //The Info query [KEY,...] for info:
    void processInfoQuery( std::ostream& os, const Info& info,
                           const Query& query )
    {
      if ( query.empty() )
        NCRYSTAL_THROW( BadInput, "Invalid JSON query (query is empty)" );
      const auto& key = query.front();
      constexpr auto sv_list = StrView::make("list");
      constexpr auto sv_structure = StrView::make("structure");
      constexpr auto sv_sites = StrView::make("sites");
      constexpr auto sv_debyeaxes = StrView::make("debyeaxes");
      constexpr auto sv_kernel = StrView::make("kernel");
      constexpr auto sv_cfgdata = StrView::make("cfgdata");
      constexpr auto sv_basic = StrView::make("basic");
      constexpr auto sv_bulk = StrView::make("bulk");
      constexpr auto sv_braggthreshold = StrView::make("braggthreshold");
      constexpr auto sv_atomdatatable = StrView::make("atomdatatable");
      constexpr auto sv_composition = StrView::make("composition");
      constexpr auto sv_atominfos = StrView::make("atominfos");
      constexpr auto sv_atompositions = StrView::make("atompositions");
      constexpr auto sv_dyninfos = StrView::make("dyninfos");
      constexpr auto sv_vdos = StrView::make("vdos");
      constexpr auto sv_hkl = StrView::make("hkl");
      constexpr auto sv_hklinfo = StrView::make("hklinfo");
      constexpr auto sv_hklindices = StrView::make("hklindices");
      constexpr auto sv_customsections = StrView::make("customsections");
      constexpr auto sv_customsection = StrView::make("customsection");
      constexpr auto sv_dump = StrView::make("dump");
      constexpr auto sv_dspacing = StrView::make("dspacing");
      if ( key == sv_kernel ) {
        queryimpl_kernel( os, info, query );
        return;
      }
      if ( key == sv_atompositions ) {
        queryimpl_atompositions( os, info, query );
        return;
      }
      if ( key == sv_vdos ) {
        queryimpl_vdos( os, info, query );
        return;
      }
      if ( key == sv_hkl ) {
        queryimpl_hkl( os, info, query );
        return;
      }
      if ( key == sv_hklindices ) {
        queryimpl_hklindices( os, info, query );
        return;
      }
      if ( key == sv_customsection ) {
        queryimpl_customsection( os, info, query );
        return;
      }
      if ( key == sv_dump ) {
        queryimpl_dump( os, info, query );
        return;
      }
      if ( key == sv_dspacing ) {
        queryimpl_dspacing( os, info, query );
        return;
      }
      if ( query.size() != 1 )
        NCRYSTAL_THROW2(BadInput, "Invalid Info JSON query (no arguments"
                        " should follow key \""<<key<<"\")");
      if ( key == sv_list ) {
        os << "[\"structure\",\"sites\",\"debyeaxes\","
           << "\"kernel\",\"cfgdata\",\"basic\",\"bulk\","
           << "\"braggthreshold\",\"atomdatatable\",\"composition\","
           << "\"atominfos\",\"atompositions\",\"dyninfos\",\"vdos\","
           << "\"hklinfo\",\"hkl\",\"hklindices\",\"customsections\","
           << "\"customsection\",\"dump\",\"dspacing\"]";
      } else if ( key == sv_structure ) {
        queryimpl_structure( os, info );
      } else if ( key == sv_sites ) {
        queryimpl_sites( os, info );
      } else if ( key == sv_debyeaxes ) {
        queryimpl_debyeaxes( os, info );
      } else if ( key == sv_basic ) {
        queryimpl_basic( os, info );
      } else if ( key == sv_bulk ) {
        queryimpl_bulk( os, info );
      } else if ( key == sv_braggthreshold ) {
        //Bragg threshold (Aa), or null if not crystalline:
        streamJSON( os, info.getBraggThreshold() );
      } else if ( key == sv_atomdatatable ) {
        queryimpl_atomdatatable( os, info );
      } else if ( key == sv_composition ) {
        queryimpl_composition( os, info );
      } else if ( key == sv_hklinfo ) {
        queryimpl_hklinfo( os, info );
      } else if ( key == sv_atominfos ) {
        queryimpl_atominfos( os, info );
      } else if ( key == sv_dyninfos ) {
        queryimpl_dyninfos( os, info );
      } else if ( key == sv_customsections ) {
        queryimpl_customsections( os, info );
      } else if ( key == sv_cfgdata ) {
        //The cfg variables of Info::getCfgData, as [[name,value],...]:
        Cfg::CfgManip::streamJSON( info.getCfgData(), os );
      } else {
        NCRYSTAL_THROW2(BadInput, "Invalid Info JSON query key: \""<<key<<'"');
      }
    }
  }
}

namespace NCRYSTAL_NAMESPACE {
  namespace {
    struct InfoHandle final : QueryImpl::HandleBase {
      InfoHandle( shared_obj<const Info> i ) : info( std::move( i ) ) {}
      shared_obj<const Info> info;
    };
    struct MatCfgHandle final : QueryImpl::HandleBase {
      MatCfgHandle( MatCfg c ) : cfg( std::move( c ) ) {}
      MatCfg cfg;
    };
    //A scatter or absorption process with its own cache (so a handle must
    //only be used by one thread at a time):
    struct ProcessHandle final : QueryImpl::HandleBase {
      ProcessHandle( shared_obj<const ProcImpl::Process> p )
        : proc( std::move( p ) ) {}
      shared_obj<const ProcImpl::Process> proc;
      mutable CachePtr cache;
    };
    std::string addProcessHandle( shared_obj<const ProcImpl::Process> p )
    {
      return QueryImpl::addHandle( makeSO<ProcessHandle>( std::move( p ) ) );
    }
    //A random number stream (so a handle must only be used by one thread at
    //a time):
    struct RNGHandle final : QueryImpl::HandleBase {
      RNGHandle( shared_obj<RNGStream> r ) : rng( std::move( r ) ) {}
      shared_obj<RNGStream> rng;
    };
    std::string addRNGHandle( shared_obj<RNGStream> r )
    {
      return QueryImpl::addHandle( makeSO<RNGHandle>( std::move( r ) ) );
    }
  }
  void processRNGHandleQuery( std::ostream&, const Query& );
  void processInfoHandleQuery( std::ostream&, const Query& );
  void processProcessHandleQuery( std::ostream&, const Query&,
                                  const QueryArrays& );
  void processCreateHandleQuery( std::ostream&, const Query& );
}

std::string NC::createInfoQueryHandle( shared_obj<const Info> info )
{
  return QueryImpl::addHandle( makeSO<InfoHandle>( std::move( info ) ) );
}

void NC::processInfoHandleQuery( std::ostream& os, const Query& query )
{
  //["infohandle",ID,"phasehandle",IDX]: the id of a new query handle for phase
  //IDX of the Info object of query handle ID (to be released by the caller).
  //["infohandle",ID,"warnings"]: list of the warnings emitted while making
  //the Info object of query handle ID (see FactImpl::warnings).
  //["infohandle",ID,KEY,...]: the Info query [KEY,...] for the Info object of
  //query handle ID:
  const auto n = query.size();
  if ( n < 3 )
    NCRYSTAL_THROW( BadInput, "Invalid JSON query (correct usage:"
                    " [\"infohandle\",ID,KEY,...])" );
  const auto& h = QueryImpl::getHandle<InfoHandle>( query.at(1) );
  if ( query.at(2) == "warnings" ) {
    if ( n != 3 )
      NCRYSTAL_THROW( BadInput, "Invalid JSON query (correct usage:"
                      " [\"infohandle\",ID,\"warnings\"])" );
    streamJSON( os, FactImpl::warnings( h.info ) );
    return;
  }
  if ( query.at(2) == "phasehandle" ) {
    if ( n != 4 )
      NCRYSTAL_THROW( BadInput, "Invalid JSON query (correct usage:"
                      " [\"infohandle\",ID,\"phasehandle\",IDX])" );
    const auto& phases = h.info->getPhases();
    if ( phases.empty() )
      NCRYSTAL_THROW( BadInput, "Info object is not multi-phase" );
    const auto idx = str2uint64( query.at(3), "Invalid phase index" );
    if ( !( idx < phases.size() ) )
      NCRYSTAL_THROW2( BadInput, "Phase index " << idx
                       << " out of range (number of phases: "
                       << phases.size() << ")" );
    streamJSON( os, createInfoQueryHandle
                ( phases.at( static_cast<std::size_t>( idx ) ).second ) );
    return;
  }
  Query sub;
  for ( auto i : ncrange( std::size_t(2), query.size() ) )
    sub.push_back( query.at(i) );
  processInfoQuery( os, h.info, sub );
}

void NC::processCreateHandleQuery( std::ostream& os, const Query& query )
{
  //["createhandle",TYPE,...]: the id of a new query handle of type TYPE (which
  //must be released by the caller):
  //
  //  ["createhandle","matcfg",CFGSTR]: MatCfg of a cfg-string.
  //  ["createhandle","matcfg",CFGSTR,TEXTDATA,DATATYPE]:
  //    MatCfg of text data (DATATYPE empty to detect it) and cfg-string
  //    parameters.
  //  ["createhandle","info",MATCFGID]: Info object of MatCfg handle MATCFGID.
  //  ["createhandle","scatter",MATCFGID] and ["createhandle","absorption",
  //    MATCFGID]: scatter or absorption process (see "processhandle").
  //  ["createhandle","multi",MATCFGID]: all three, as {"info":ID,
  //    "scatter":ID,"absorption":ID}.
  //  ["createhandle","rng",SEED] and ["createhandle","rng","state",STATE]:
  //    NCrystal's built-in random number stream from a seed (unsigned 64 bit
  //    integer) or from a state (see "rnghandle").
  const auto n = query.size();
  const StrView type = ( n >= 2 ? query.at(1) : StrView() );
  if ( type == "matcfg" ) {
    if ( n == 3 ) {
      streamJSON( os, QueryImpl::addHandle
                  ( makeSO<MatCfgHandle>( MatCfg( query.at(2).to_string() ) ) ) );
      return;
    }
    if ( n == 5 ) {
      auto cfg = MatCfg::createFromRawData( query.at(3).to_string(),
                                            query.at(2).to_string(),
                                            query.at(4).to_string() );
      streamJSON( os, QueryImpl::addHandle
                  ( makeSO<MatCfgHandle>( std::move( cfg ) ) ) );
      return;
    }
    NCRYSTAL_THROW( BadInput, "Invalid JSON query (correct usage:"
                    " [\"createhandle\",\"matcfg\",CFGSTR] or"
                    " [\"createhandle\",\"matcfg\",CFGSTR,TEXTDATA,"
                    "DATATYPE])" );
  }
  if ( type == "info" ) {
    if ( n != 3 )
      NCRYSTAL_THROW( BadInput, "Invalid JSON query (correct usage:"
                      " [\"createhandle\",\"info\",MATCFGID])" );
    streamJSON( os, createInfoQueryHandle
                ( createInfo( QueryImpl::getHandle<MatCfgHandle>
                              ( query.at(2) ).cfg ) ) );
    return;
  }
  if ( type == "scatter" || type == "absorption" ) {
    if ( n != 3 )
      NCRYSTAL_THROW2( BadInput, "Invalid JSON query (correct usage:"
                       " [\"createhandle\",\"" << type << "\",MATCFGID])" );
    const auto& cfg = QueryImpl::getHandle<MatCfgHandle>( query.at(2) ).cfg;
    streamJSON( os, addProcessHandle( type == "scatter"
                                      ? FactImpl::createScatter( cfg )
                                      : FactImpl::createAbsorption( cfg ) ) );
    return;
  }
  if ( type == "multi" ) {
    if ( n != 3 )
      NCRYSTAL_THROW( BadInput, "Invalid JSON query (correct usage:"
                      " [\"createhandle\",\"multi\",MATCFGID])" );
    //Creating all objects before any handles, so nothing is left on errors:
    const auto& cfg = QueryImpl::getHandle<MatCfgHandle>( query.at(2) ).cfg;
    auto info = createInfo( cfg );
    auto scat = FactImpl::createScatter( cfg );
    auto abs = FactImpl::createAbsorption( cfg );
    streamJSONDictEntry( os, "info", createInfoQueryHandle( std::move( info ) ),
                         JSONDictPos::FIRST );
    streamJSONDictEntry( os, "scatter", addProcessHandle( std::move( scat ) ) );
    streamJSONDictEntry( os, "absorption",
                         addProcessHandle( std::move( abs ) ),
                         JSONDictPos::LAST );
    return;
  }
  if ( type == "rng" ) {
    if ( n == 3 ) {
      const auto seed = str2uint64( query.at(2), "Invalid seed" );
      streamJSON( os, addRNGHandle( createBuiltinRNG( seed ) ) );
      return;
    }
    if ( n == 4 && query.at(2) == "state" ) {
      RNGStreamState state{ query.at(3).to_string() };
      if ( !stateIsFromBuiltinRNG( state ) )
        NCRYSTAL_THROW( BadInput, "Invalid state of NCrystal's built-in random"
                        " number stream" );
      streamJSON( os, addRNGHandle( createBuiltinRNG( state ) ) );
      return;
    }
    NCRYSTAL_THROW( BadInput, "Invalid JSON query (correct usage:"
                    " [\"createhandle\",\"rng\",SEED] or"
                    " [\"createhandle\",\"rng\",\"state\",STATE])" );
  }
  NCRYSTAL_THROW( BadInput, "Invalid JSON query (correct usage:"
                  " [\"createhandle\",TYPE,...] with TYPE \"matcfg\","
                  " \"info\", \"scatter\", \"absorption\", \"multi\""
                  " or \"rng\")" );
}

void NC::processProcessHandleQuery( std::ostream& os, const Query& query,
                                    const QueryArrays& arrays )
{
  //["processhandle",ID,KEY,...]: for the process of query handle ID:
  //
  //  "describe": {"name":...,"type":"scatter"|"absorption","uid":...,
  //    "isoriented":...,"domain":[EMIN,EMAX],"details":{...}} (domain in eV,
  //    details as from ProcImpl::Process::jsonDescription).
  //  "xsect" with the array EKIN: cross sections (barn per atom, huge array)
  //    at the energies EKIN (eV).
  //  "xsectoriented" with the arrays EKIN,DIRX,DIRY,DIRZ: the same for
  //    neutron directions (arrays of the same length as EKIN, or of length 1
  //    for all).
  //  "clone": id of a new handle for the same process, with its own cache.
  //  "warnings": list of the warnings emitted while making the process
  //    (see FactImpl::warnings).
  //  "sample",RNGID,EKIN,N: N scatterings at energy EKIN (eV) with random
  //    numbers from the rng handle RNGID, as {"ekin":...,"mu":...} (huge
  //    arrays of final energies and cosines of scattering angles).
  //  "sampleoriented",RNGID,EKIN,DIRX,DIRY,DIRZ,N: the same for a neutron
  //    direction, as {"ekin":...,"dirx":...,"diry":...,"dirz":...}.
  //The same rng state and arguments always give the same results.
  const auto n = query.size();
  if ( n < 3 )
    NCRYSTAL_THROW( BadInput, "Invalid JSON query (correct usage:"
                    " [\"processhandle\",ID,KEY,...])" );
  const auto& h = QueryImpl::getHandle<ProcessHandle>( query.at(1) );
  const auto& proc = *h.proc;
  const auto key = query.at(2);
  auto usage = [&key]( const char * args, const char * after = "" )
  {
    NCRYSTAL_THROW2( BadInput, "Invalid JSON query (correct usage:"
                     " [\"processhandle\",ID,\"" << key << '"'
                     << args << "]" << after << ")" );
  };
  if ( key == "describe" ) {
    if ( n != 3 )
      usage("");
    streamJSONDictEntry( os, "name", proc.name(), JSONDictPos::FIRST );
    streamJSONDictEntry( os, "type",
                         ( proc.processType() == ProcessType::Scatter
                           ? "scatter" : "absorption" ) );
    streamJSONDictEntry( os, "uid", proc.getUniqueID().value );
    streamJSONDictEntry( os, "isoriented", proc.isOriented() );
    const auto dom = proc.domain();
    os << ",\"domain\":[";
    streamJSON( os, dom.elow.dbl() );
    os << ',';
    streamJSON( os, dom.ehigh.dbl() );
    os << "],\"details\":" << proc.jsonDescription() << '}';
    return;
  }
  if ( key == "clone" ) {
    if ( n != 3 )
      usage("");
    streamJSON( os, addProcessHandle( h.proc ) );
    return;
  }
  if ( key == "warnings" ) {
    if ( n != 3 )
      usage("");
    streamJSON( os, FactImpl::warnings( h.proc ) );
    return;
  }
  if ( key == "xsect" ) {
    if ( n != 3 || arrays.size() != 1 )
      usage( "", " with the array EKIN" );
    VectD v( arrays[0].begin(), arrays[0].end() );
    for ( auto& e : v )
      e = proc.crossSectionIsotropic( h.cache, NeutronEnergy{ e } ).dbl();
    streamJSONHugeDblVect( os, std::move( v ) );
    return;
  }
  if ( key == "xsectoriented" ) {
    if ( n != 3 || arrays.size() != 4 )
      usage( "", " with the arrays EKIN,DIRX,DIRY,DIRZ" );
    VectD v( arrays[0].begin(), arrays[0].end() );
    Span<const double> dir[3];
    for ( auto i : ncrange( 3 ) ) {
      dir[i] = arrays[ 1 + i ];
      if ( dir[i].size() != 1 && dir[i].size() != v.size() )
        NCRYSTAL_THROW( BadInput, "Direction arrays must have length 1 or the"
                        " length of the energy array" );
    }
    for ( auto j : ncrange( v.size() ) ) {
      auto d = [&dir,j]( int i )
      {
        return dir[i].size() == 1 ? dir[i][0] : dir[i][j];
      };
      vectAt( v, j ) = proc.crossSection( h.cache,
                                          NeutronEnergy{ vectAt( v, j ) },
                                          NeutronDirection{ d(0), d(1), d(2) }
                                          ).dbl();
    }
    streamJSONHugeDblVect( os, std::move( v ) );
    return;
  }
  if ( key == "sample" || key == "sampleoriented" ) {
    const bool oriented = ( key == "sampleoriented" );
    if ( n != ( oriented ? 9u : 6u ) )
      usage( oriented ? ",RNGID,EKIN,DIRX,DIRY,DIRZ,N" : ",RNGID,EKIN,N" );
    if ( proc.processType() != ProcessType::Scatter )
      NCRYSTAL_THROW( BadInput, "Sampling requires a scatter process" );
    auto rng = QueryImpl::getHandle<RNGHandle>( query.at(3) ).rng;
    const NeutronEnergy ekin{ str2dbl( query.at(4), "Invalid energy" ) };
    const auto nsample = str2uint64( query.at( n - 1 ), "Invalid number of"
                                     " samples" );
    VectD res_ekin, res_a, res_b, res_c;
    res_ekin.reserve( nsample );
    res_a.reserve( nsample );
    if ( !oriented ) {
      for ( std::uint64_t i = 0; i < nsample; ++i ) {
        auto o = proc.sampleScatterIsotropic( h.cache, rng, ekin );
        res_ekin.push_back( o.ekin.dbl() );
        res_a.push_back( o.mu.dbl() );
      }
    } else {
      NeutronDirection dir;
      for ( auto i : ncrange( 3 ) )
        dir[i] = str2dbl( query.at( 5 + i ), "Invalid direction" );
      res_b.reserve( nsample );
      res_c.reserve( nsample );
      for ( std::uint64_t i = 0; i < nsample; ++i ) {
        auto o = proc.sampleScatter( h.cache, rng, ekin, dir );
        res_ekin.push_back( o.ekin.dbl() );
        res_a.push_back( o.direction[0] );
        res_b.push_back( o.direction[1] );
        res_c.push_back( o.direction[2] );
      }
    }
    os << "{\"ekin\":";
    streamJSONHugeDblVect( os, std::move( res_ekin ) );
    os << ( oriented ? ",\"dirx\":" : ",\"mu\":" );
    streamJSONHugeDblVect( os, std::move( res_a ) );
    if ( oriented ) {
      os << ",\"diry\":";
      streamJSONHugeDblVect( os, std::move( res_b ) );
      os << ",\"dirz\":";
      streamJSONHugeDblVect( os, std::move( res_c ) );
    }
    os << '}';
    return;
  }
  NCRYSTAL_THROW2( BadInput, "Invalid process handle query key: \""
                   << key << '"' );
}

void NC::processRNGHandleQuery( std::ostream& os, const Query& query )
{
  //["rnghandle",ID,KEY,...]: for the random number stream of query handle ID:
  //
  //  "state": its state (for ["createhandle","rng","state",STATE]).
  //  "createjumped": id of a new handle with an independent stream (as
  //    RNGStream::createJumped).
  const auto n = query.size();
  if ( n < 3 )
    NCRYSTAL_THROW( BadInput, "Invalid JSON query (correct usage:"
                    " [\"rnghandle\",ID,KEY,...])" );
  auto& rng = QueryImpl::getHandle<RNGHandle>( query.at(1) ).rng;
  const auto key = query.at(2);
  if ( key == "state" && n == 3 ) {
    streamJSON( os, rng->getState().get() );
    return;
  }
  if ( key == "createjumped" && n == 3 ) {
    if ( !rng->isJumpCapable() )
      NCRYSTAL_THROW( BadInput, "Random number stream can not jump" );
    streamJSON( os, addRNGHandle( rng->createJumped() ) );
    return;
  }
  NCRYSTAL_THROW( BadInput, "Invalid JSON query (correct usage:"
                  " [\"rnghandle\",ID,\"state\"] or [\"rnghandle\",ID,"
                  "\"createjumped\"])" );
}
