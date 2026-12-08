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
#include "NCrystal/internal/extd_utils/NCPlaneProvider.hh"
#include "NCrystal/internal/dyninfoutils/NCDynInfoUtils.hh"
#include "NCrystal/internal/dyninfoutils/NCVDOSDebyeGroup.hh"
#include "NCrystal/internal/dyninfoutils/NCVDOSDebyeAniso.hh"
#include "NCrystal/internal/vdos/NCVDOSAniso.hh"
#include "NCrystal/internal/vdos/NCVDOSDebyeXS.hh"
#include "NCrystal/interfaces/NCProcImpl.hh"
#include "NCrystal/interfaces/NCInfo.hh"
#include "NCrystal/interfaces/NCSCOrientation.hh"
#include "NCrystal/internal/powderbragg/NCPowderBragg.hh"
#include "NCrystal/internal/scbragg/NCSCBragg.hh"
#include "NCrystal/internal/lcbragg/NCLCBragg.hh"
#include "NCrystal/internal/bkgdextcurve/NCBkgdExtCurve.hh"
#include "NCrystal/internal/freegas/NCFreeGas.hh"
#include "NCrystal/internal/elincscatter/NCElIncScatter.hh"
#include "NCrystal/internal/sablegacy/NCSABScatterLegacy.hh"
#include "NCrystal/internal/sabscatter/NCSABScatter.hh"
#include "NCrystal/internal/sabscatter/NCVDOSDebyeGroupScatter.hh"
#include "NCrystal/internal/sab/NCSABFactory.hh"
#include "NCrystal/internal/sablegacy/NCSABLegacyFactory.hh"
#include "NCrystal/internal/utils/NCString.hh"
#include "NCrystal/internal/utils/NCMath.hh"
#include "NCrystal/internal/utils/NCMsg.hh"
#include "NCrystal/internal/extd_utils/NCProcCompBldr.hh"
#include "NCrystal/internal/extd_utils/NCOrientUtils.hh"
#include "NCrystal/internal/fact_utils/NCFactoryUtils.hh"

namespace NC = NCrystal;
namespace NCDI = NCrystal::DynInfoUtils;

///////////////////////////////////////////////////////////////////////////////////
// The standard Scatter factory. Will accept with priority 100 any request for   //
// which the inelas parameter has a known value ("auto","external","dyninfo",    //
// etc.). Thus, custom non-standard Scatter factories will have to use a         //
// non-standard value of the inelas parameter in order to get precedence (for    //
// when the standard Scatter factory should still be accessible for some         //
// configurations), or merely return a priority below 100 (for when the standard //
// Scatter factory should be completely replaced).                               //
///////////////////////////////////////////////////////////////////////////////////

namespace NCRYSTAL_NAMESPACE {

  namespace {

    //A VDOSDebye entry (an @DYNINFO entry, or an AtomInfo with
    //inelas=vdosdebye), and entries per (mass,temperature):
    struct DebyeEntry {
      const void * id;//the source object
      std::string label;//for messages
      double fraction;
      SigmaBound boundXS;
      DebyeTemperature debyeTemperature;
      Optional<VDOS::DisplacementShapesPtr> shapes;//if anisotropic
    };

    //Kernel options of an entry, with the order scale factors (if any) only
    //for VDOS entries:
    NCDI::KernelOptions
    kernelOptions( const DI_ScatKnl* di, VDOS::VDOSLux vdoslux,
                   const std::function<VDOS::PhononOrderScaling
                                       (const AtomData&)>& orderScaling )
    {
      NCDI::KernelOptions opts;
      opts.vdoslux = vdoslux;
      if ( orderScaling && dynamic_cast<const DI_VDOS*>( di ) )
        opts.orderScaling = orderScaling( di->atomData() );
      return opts;
    }

    //The shapes of the anisotropic displacements of an atom with a Debye
    //model, if any, for its inelastic scattering at vdoslux:
    Optional<VDOS::DisplacementShapesPtr>
    shapesOfAtom( const AtomInfo* ai, VDOS::VDOSLux vdoslux,
                  DebyeTemperature tdebye, Temperature temp )
    {
      if ( !ai )
        return NullOpt;
      return VDOS::prepareInelasticShapes
        ( VDOS::extractDisplacementShapes( *ai ), vdoslux, tdebye, temp,
          ai->atomData().averageMassAMU() );
    }
    using DebyeGroups = std::map<std::pair<double,double>,
                                 std::vector<DebyeEntry>>;

    //Adds a VDOSDebyeGroupScatter component per group (see
    //NCVDOSDebyeGroup.hh) if vdoslux and knllux allow grouping, except for
    //groups with masses not supported by VDOSDebyeXS (with a warning). Throws
    //CalcError for T/TDebye beyond the supported maximum. Scales are
    //fraction*boundXS relative to the largest boundXS of the group, so they
    //(and the cached data) do not change when all boundXS values of a group
    //are changed by the same factor. Returns the ids of the entries handled:
    std::set<const void*> addVDOSDebyeGroups( Utils::ProcCompBldr& components,
                                              DebyeGroups groups,
                                              VDOS::VDOSLux vdosluxCfg,
                                              int knllux )
    {
      std::set<const void*> handled;
      if ( !vdosluxCfg.allowGrouping() || knllux == -1 )
        return handled;
      const auto massRange = VDOS::VDOSDebyeXS::massRange();
      for ( auto& g : groups ) {
        const AtomMass mass{ g.first.first };
        const Temperature temp{ g.first.second };
        auto& entries = g.second;
        if ( !( mass.dbl() >= massRange.first.dbl()
                && mass.dbl() <= massRange.second.dbl() ) ) {
          const bool one = entries.size() == 1;
          NCRYSTAL_WARN("The "<<entries.size()<<" @DYNINFO "
                        <<( one ? "entry" : "entries" )<<" of type"
                        " vdosdebye with mass "<<mass<<" ("<<temp
                        <<") "<<( one ? "is" : "are" )<<" not handled"
                        " together (VDOSDebyeGroupScatter), since that mass"
                        " is outside the supported range ("<<massRange.first
                        <<"-"<<massRange.second<<"). Each entry gets its"
                        " own phonon expansion instead, which can be"
                        " slow.");
          continue;
        }
        for ( auto& e : entries ) {
          //(with shapes: the lowest Debye temperature of the axes)
          const double tdmin
            = ( e.shapes.has_value()
                ? NCDI::createDebyeAxes( e.debyeTemperature, temp, mass,
                                         e.shapes.value().shapes() )
                  .front().debyeTemperature.dbl()
                : e.debyeTemperature.dbl() );
          const double tt = temp.dbl() / tdmin;
          if ( tt > VDOS::VDOSDebyeXS::maxTOverTDebye() )
            NCRYSTAL_THROW2(CalcError,"The VDOSDebye entry for "<<e.label
                            <<" (TDebye="<<e.debyeTemperature<<") at T="
                            <<temp<<" has T/TDebye="<<fmt(tt,"%.4g")
                            <<", above the maximum of "
                            <<fmt(VDOS::VDOSDebyeXS::maxTOverTDebye())
                            <<" supported by the grouped VDOSDebye"
                            " treatment. To instead use a separate phonon"
                            " expansion for each entry (which has no such"
                            " hard limit, but can be slower to initialise),"
                            " add 100 to the vdoslux value, i.e. use"
                            " vdoslux="<<vdosluxCfg.raw()+100<<".");
        }
        //Canonical order (results independent of the order of the sources):
        std::sort( entries.begin(), entries.end(),
                   []( const DebyeEntry& a, const DebyeEntry& b )
                   {
                     return std::make_tuple( a.debyeTemperature.dbl(),
                                             a.fraction, a.boundXS.dbl() )
                       < std::make_tuple( b.debyeTemperature.dbl(),
                                          b.fraction, b.boundXS.dbl() );
                   } );
        double sbmax = 0.0;
        for ( auto& e : entries )
          sbmax = ncmax( sbmax, e.boundXS.dbl() );
        std::vector<DynInfoUtils::DebyeTempAndScale> scales;
        StableSum ftot, stot;
        for ( auto& e : entries ) {
          scales.push_back( { e.fraction * ( e.boundXS.dbl() / sbmax ),
                              e.debyeTemperature, e.shapes } );
          ftot.add( e.fraction );
          stot.add( scales.back().scale );
          handled.insert( e.id );
        }
        const double frac = ftot.sum();
        const SigmaBound sb{ sbmax * stot.sum() / frac };
        components.addfct_cl([scales,mass,temp,vdosluxCfg,knllux,frac,sb]()
        {
          ProcImpl::ProcComposition::ComponentList complist;
          auto data = DynInfoUtils::createVDOSDebyeGroupData( scales, temp,
                                                              mass,
                                                              vdosluxCfg,
                                                              knllux );
          complist.emplace_back( frac, makeSO<VDOSDebyeGroupScatter>
                                 ( std::move( data ), sb ) );
          return complist;
        });
      }
      return handled;
    }
  }

  class PlaneProviderWCutOff : public PlaneProvider {
  public:

    //Wraps plane provider and provides only those planes above or below a given
    //threshold. Will assume ownership of wrapped plane provider; If
    //select_above is true, only planes with dspacing >= cutoff will be
    //returned, if above is false, only planes with dspacing<cutoff will be returned;
    PlaneProviderWCutOff(double dcut, std::unique_ptr<PlaneProvider> pp)
      : PlaneProvider(), m_pp(std::move(pp)), m_dcut(dcut) { nc_assert(m_pp); m_pp->prepareLoop(); }
    virtual ~PlaneProviderWCutOff() {}

    Optional<Plane> getNextPlane() override {
      //double& dspacing, double& fsq, Vector& demi_normal
      Optional<Plane> res;
      while ( ( res = m_pp->getNextPlane() ).has_value() ) {
        if ( res.value().dspacing>=m_dcut ) {
          return res;
        } else {
          const double fsq = res.value().fsq * 2;//getNextPlane provides demi-normals, e.g. only half of the normals.
          if (m_withheldPlanes.empty()||m_withheldPlanes.back().first!=res.value().dspacing)
            m_withheldPlanes.emplace_back(res.value().dspacing,fsq);
          else
            m_withheldPlanes.back().second += fsq;
        }
      }
      return NullOpt;
    }

    void prepareLoop() override { m_pp->prepareLoop(); m_withheldPlanes.clear(); }
    bool canProvide() const override { return m_pp->canProvide(); }
    bool hasPlanesWithheldInLastLoop() const { return !m_withheldPlanes.empty(); };
    PowderBragg::VectDFM&& consumePlanesWithheldInLastLoop()
    {
      return std::move(m_withheldPlanes);
    };

  private:
    std::unique_ptr<PlaneProvider> m_pp;
    double m_dcut;
    PowderBragg::VectDFM m_withheldPlanes;
  };

  namespace {

    //Single crystal Bragg diffraction is modelled in the frame of the crystal,
    //so the models can be shared (via the cache below) between all
    //orientations of a given crystal.

    struct SCModel {
      //Either an SCBragg or an LCBragg model:
      std::shared_ptr<const SCBragg::Model> sc;
      std::shared_ptr<const LCBragg::Model> lc;
      ProcImpl::OptionalProcPtr powder;//planes below sccutoff (if any)
    };

    //Info uid, mos, mosprec, sccutoff, lcmode, and lcaxis (null vector if not
    //a layered crystal):
    using SCModelKey_Thin = std::tuple<UniqueIDValue,double,double,double,
                                       std::int_least32_t,
                                       double,double,double>;
    struct SCModelKey {
      SCModelKey_Thin thin_key;
      InfoPtr info;
    };

    struct SCModelKeyThinner {
      using key_type = SCModelKey;
      using thinned_key_type = SCModelKey_Thin;
      template <class TMap>
      static typename TMap::mapped_type&
      cacheMapLookup( TMap& map, const key_type& key,
                      Optional<thinned_key_type>& tkey )
      {
        if ( !tkey.has_value() )
          tkey = key.thin_key;
        return map[tkey.value()];
      }
    };

    //No strong refs kept: models are kept alive by the processes using them.
    class SCModelFactory final
      : public CachedFactoryBase<SCModelKey,SCModel,0,SCModelKeyThinner> {
    public:
      const char* factoryName() const final { return "SCModelFactory"; }

      std::string keyToString( const SCModelKey& key ) const final
      {
        const auto& k = key.thin_key;
        std::ostringstream ss;
        ss<<"(Info id="<<std::get<0>(k).value
          <<";mos="<<fmt(std::get<1>(k))
          <<";mosprec="<<fmt(std::get<2>(k))
          <<";sccutoff="<<fmt(std::get<3>(k))
          <<";lcmode="<<std::get<4>(k)
          <<";lcaxis="<<fmt(std::get<5>(k))<<','<<fmt(std::get<6>(k))
          <<','<<fmt(std::get<7>(k))<<")";
        return ss.str();
      }

    protected:
      ShPtr actualCreate( const SCModelKey& key ) const final
      {
        const auto& k = key.thin_key;
        const Info& info = key.info;
        const MosaicityFWHM mos{ std::get<1>(k) };
        const double mosprec = std::get<2>(k);
        const double sccutoff = std::get<3>(k);
        const Vector lcaxis( std::get<5>(k), std::get<6>(k), std::get<7>(k) );

        //TODO: factory function somewhere for this, so can be easily created directly in test-code?
        auto sc_pp = createStdPlaneProvider( key.info );
        PlaneProviderWCutOff* ppwcutoff(nullptr);
        if ( sccutoff && sccutoff > info.hklDMinVal() ) {
          //Improve efficiency by treating planes with dspacing less than
          //sccutoff as having isotropic mosaicity distribution.
          auto tmp = ncmake_unique<PlaneProviderWCutOff>( sccutoff,
                                                          std::move(sc_pp) );
          ppwcutoff = tmp.get();
          sc_pp = std::move(tmp);
          nc_assert( sc_pp!=nullptr
                     && (void*)sc_pp.get()==(void*)ppwcutoff );
        }

        SCModel model;
        if ( lcaxis.isStrictNullVector() )
          model.sc = SCBragg::createModel( info, mos, 0.0, sc_pp.get(),
                                           mosprec, 0.0 );
        else
          model.lc = LCBragg::createModel( info, mos, lcaxis.as<LCAxis>(),
                                           std::get<4>(k), 0.0, sc_pp.get(),
                                           mosprec, 0.0 );
        if ( ppwcutoff && ppwcutoff->hasPlanesWithheldInLastLoop() ) {
          nc_assert_always(info.hasStructureInfo());
          const double v0natoms
            = ( info.getStructureInfo().volume
                * info.getStructureInfo().n_atoms_average );
          model.powder = makeSO<PowderBragg>
            ( v0natoms, ppwcutoff->consumePlanesWithheldInLastLoop() );
        }
        return std::make_shared<const SCModel>( std::move(model) );
      }
    };

    SCModelFactory& getSCModelFactory()
    {
      static SCModelFactory s_fact;
      return s_fact;
    }
  }

  class StdScatFact : public FactImpl::ScatterFactory {
  public:
    const char * name() const noexcept final { return "stdscat"; }

    Priority query( const FactImpl::ScatterRequest& cfg ) const final
    {
      return analyseCfg( cfg ).able ? Priority{100} : Priority{Priority::Unable};
    }

    ProcImpl::ProcPtr produce( const FactImpl::ScatterRequest& cfg ) const final
    {
      //Analyse and extract info:
      auto ana = analyseCfg( cfg );
      if ( !ana.able )
        NCRYSTAL_THROW2(LogicError,"Could not create ProcImpl process for cfg=\""<<cfg
                        <<"\" (this factory-produce method should not have been called)");

      const Info& info = cfg.info();
      const auto& inelas = ana.inelas;
      const VDOS::VDOSLux vdosluxCfg( cfg.get_vdoslux() );

      nc_assert_always(isOneOf(inelas,"0","external","dyninfo","vdosdebye","freegas"));

      //Unofficial hacks in @CUSTOM_UNOFFICIALHACKS section for special hacks
      //that are needed for various tests, preliminary support of new materials,
      //or special plugins.
      auto getUnofficialHack = [&info]( const std::string& keyword ) -> Optional<VectS>
      {
        auto n = info.countCustomSections( "UNOFFICIALHACKS" );
        if ( n == 0 )
          return NullOpt;
        if ( n > 1 )
          NCRYSTAL_THROW(BadInput,"Only one CUSTOM_UNOFFICIALHACKS section is allowed in input.");
        for ( auto& line : info.getCustomSection("UNOFFICIALHACKS") )
          if ( line.at(0) == keyword )
            return VectS(std::next(line.begin()),line.end());
        return NullOpt;
      };

      ///////////////////////////////////////////////////////////////////////////////////////////////////////////
      //Collect components:

      Utils::ProcCompBldr components;
      //components.clearQueueFct();

      ///////////////////////////////////////////////////////////////////////////////////////////////////////////
      //Crystals: Incoherent-elastic component:
      if ( cfg.get_incoh_elas() && info.isCrystalline() ) {
        if ( ElIncScatter::hasSufficientInfo(info) )
          components.add(makeSO<ElIncScatter>(info));
      }

      ///////////////////////////////////////////////////////////////////////////////////////////////////////////
      //Crystals: Coherent-elastic (Bragg) component:
      if ( cfg.get_coh_elas() && info.isCrystalline() ) {
        nc_assert(info.hasHKLInfo());
        if (cfg.isSingleCrystal()) {
          components.addfct_cl( [&cfg,&info]()
          {
            //Orientation first, so it is validated before the model is set
            //up:
            auto cry2lab = getCrystal2LabRot
              ( cfg.createSCOrientation(),
                getLatticeRots( info.getStructureInfo() ) );
            //Model key with equivalent values made identical: the lcaxis
            //(a unit vector, of either sign) and lcmode only matter for
            //layered crystals, and sccutoff only if above the smallest
            //d-spacing. The sign of lcaxis does not change the physics, but
            //for lcmode!=0 it mirrors the sampled crystallite rotations, so
            //results are statistically but not bitwise identical:
            Vector lcaxis( 0.0, 0.0, 0.0 );
            if ( cfg.isLayeredCrystal() ) {
              lcaxis = cfg.get_lcaxis().as<Vector>().unit();
              const Vector neg = lcaxis * -1.0;
              if ( std::make_tuple( neg.x(), neg.y(), neg.z() )
                   > std::make_tuple( lcaxis.x(), lcaxis.y(), lcaxis.z() ) )
                lcaxis = neg;
            }
            const auto lcmode = ( cfg.isLayeredCrystal() ? cfg.get_lcmode() : 0 );
            const double sccutoff = ( cfg.get_sccutoff() > info.hklDMinVal()
                                      ? cfg.get_sccutoff() : 0.0 );
            auto model = getSCModelFactory().create
              ( { SCModelKey_Thin{ cfg.infoUID(), cfg.get_mos().dbl(),
                                   cfg.get_mosprec(), sccutoff, lcmode,
                                   lcaxis.x(), lcaxis.y(), lcaxis.z() },
                  cfg.infoPtr() } );
            //Pointers owning the entire cache entry, to keep that alive:
            ProcImpl::ProcComposition::ComponentList cl;
            if ( model->sc )
              cl.emplace_back( makeSO<SCBragg>
                               ( SCBragg::ModelPtr( std::shared_ptr<const SCBragg::Model>
                                                    ( model, model->sc.get() ) ),
                                 cry2lab ) );
            else
              cl.emplace_back( makeSO<LCBragg>
                               ( LCBragg::ModelPtr( std::shared_ptr<const LCBragg::Model>
                                                    ( model, model->lc.get() ) ),
                                 cry2lab ) );
            if ( model->powder )
              cl.emplace_back( ProcImpl::ProcPtr{ model->powder } );
            return cl;
          });
        } else {
          components.addfct( [&info](){ return makeSO<PowderBragg>(info); } );
          //NB: Layered polycrystals get same treatment as unlayered
          //polycrystals in our current modelling.
        }
      }

      ///////////////////////////////////////////////////////////////////////////////////////////////////////////
      //Amorphous (non-crystal) solids: Incoherent and coherent elastic (via incoh. approximation) component
      if ( !info.isCrystalline() && info.stateOfMatter() == Info::StateOfMatter::Solid ) {
        bool add_inc = cfg.get_incoh_elas();
        bool add_coh = cfg.get_coh_elas();
        //Unofficial hack disabling the coherent part (for instance so plugins
        //can create their own coherent elastic based on S(Q)):
        if ( getUnofficialHack("no_cohelas_via_incohapprox_for_amorphous_solids").has_value() )
          add_coh = false;
        if ( add_inc || add_coh ) {
          ElIncScatterCfg elinc_cfg;
          elinc_cfg.use_sigma_incoherent = add_inc;
          elinc_cfg.use_sigma_coherent = add_coh;
          if ( ElIncScatter::hasSufficientInfo(info, elinc_cfg) )
            components.add(makeSO<ElIncScatter>(info,elinc_cfg));
        }
      }

      ///////////////////////////////////////////////////////////////////////////////////////////////////////////
      //Inelastic components:
      if ( inelas == "0" ) {

        //do not add anything.

      } else if ( inelas == "external" ) {

        if ( !info.providesNonBraggXSects() )
          NCRYSTAL_THROW2(BadInput,"inelas="<<inelas<<" mode requires input source which provides direct"
                          " parameterisation of (non-Bragg) scattering cross sections (try e.g. inelas=auto instead)");

        components.add(makeSO<BkgdExtCurve>(cfg.infoPtr()));

      } else {
        nc_assert_always( isOneOf(inelas,"dyninfo","freegas", "vdosdebye" ) );

        if ( !info.hasTemperature() )
          NCRYSTAL_THROW2(BadInput,"inelas="<<inelas<<" mode requires specification of material temperature");

        const auto knllux = cfg.get_knllux();

        if ( inelas != "freegas" ) {
          nc_assert_always( isOneOf(inelas,"dyninfo","vdosdebye" ) );
          nc_assert_always( knllux >= -1 && knllux <= 6 );
        }

        if ( inelas == "dyninfo" ) {

          if ( !info.hasDynamicInfo() )
            NCRYSTAL_THROW(BadInput,"inelas=dyninfo does not work for input"
                           " without specific dynamic information. It is"
                           " possible that other modes might work (try"
                           " e.g. inelas=auto instead).");

          //Unofficial hack (for testing), excluding the coherent and/or
          //incoherent part of a range of phonon orders of VDOS entries, as
          //scale factors for those orders. Syntax:
          //  vdos2sab_ignorecontrib low [high] [coherent|incoherent]
          //where high=9999 means no upper limit:
          std::function<VDOS::PhononOrderScaling(const AtomData&)> orderScaling;
          auto specialIgnoreContribs = getUnofficialHack("vdos2sab_ignorecontrib");
          if ( specialIgnoreContribs.has_value() ) {
            auto l = specialIgnoreContribs.value();
            nc_assert_always(l.size()>=1);
            std::string mode;
            if ( isOneOf(l.back(),"coherent","incoherent") ) {
              mode = l.back();
              l.pop_back();
            }
            nc_assert_always(l.size()>=1&&l.size()<=2);
            const unsigned low = str2int(l.at(0));
            const unsigned high = l.size()==2 ? str2int(l.at(1)) : low;
            nc_assert_always(low>=1&&high>=low&&high<=9999);
            orderScaling = [low,high,mode]( const AtomData& ad )
            {
              //Factor keeping the part which is not excluded:
              const double f = ( mode.empty() ? 0.0
                                 : ( mode == "coherent"
                                     ? ad.incoherentXS().dbl()
                                     : ad.coherentXS().dbl() )
                                 / ad.scatteringXS().dbl() );
              std::ostringstream ss;
              ss << low << '-';
              if ( high < 9999 )
                ss << high;
              ss << ':' << fmt( f );
              return VDOS::PhononOrderScaling( ss.str() );
            };
          }

          //At vdoslux 0-5, VDOSDebye entries with the same mass and
          //temperature form a group (see addVDOSDebyeGroups), other entries
          //are handled below:
          DebyeGroups debyeGroups;
          for ( auto& di : info.getDynamicInfoList() ) {
            auto dd = dynamic_cast<const DI_VDOSDebye*>( di.get() );
            if ( dd && dd->atomData().scatteringXS().dbl() > 0.0 )
              debyeGroups[{ dd->atomData().averageMassAMU().dbl(),
                            dd->temperature().dbl() }]
                .push_back( { dd, info.displayLabel( dd->atom().index ),
                              dd->fraction(), dd->atomData().scatteringXS(),
                              dd->debyeTemperature(),
                              shapesOfAtom( dd->correspondingAtomInfo(),
                                            vdosluxCfg, dd->debyeTemperature(),
                                            dd->temperature() ) } );
          }
          const auto inDebyeGroup
            = addVDOSDebyeGroups( components, std::move( debyeGroups ),
                                  vdosluxCfg, knllux );

          for (auto& di : info.getDynamicInfoList()) {
            const DI_ScatKnl* di_scatknl = dynamic_cast<const DI_ScatKnl*>(di.get());
            if ( di->atomData().scatteringXS().dbl() == 0.0 )
              continue;//just ignore components with no scattering cross section
            if ( inDebyeGroup.count( di.get() ) )
              continue;//handled above
            if (di_scatknl) {
              if ( knllux == -1 ) {
                //legacy:
                components.addfct_cl([di_scatknl,vdosluxCfg,orderScaling]()
                {
                  ProcImpl::ProcComposition::ComponentList complist;
                  const double scale = di_scatknl->fraction();

                  auto sabdata = NCDI::extractSABDataFromDynInfo
                    ( di_scatknl, kernelOptions( di_scatknl, vdosluxCfg,
                                                 orderScaling ) );
                  if ( !sabdata->boundXS() )
                    return complist;

                  const auto thickening
                    = ( dynamic_cast<const DI_ScatKnlDirect*>( di_scatknl )
                        ? SABLegacy::BetaThickening::IfSparse
                        : SABLegacy::BetaThickening::Off );
                  auto sabhelper
                    = SABLegacy::createScatterHelperWithCache
                    ( sabdata, di_scatknl->energyGrid(),
                      SABLegacy::LegacySABAlgOpts::DEFAULT, thickening );
                  complist.emplace_back(scale,makeSO<SABLegacy::SABScatterLegacy>( std::move(sabhelper) ));
                  return complist;
                });
              } else {
                components.addfct_cl([di_scatknl,vdosluxCfg,knllux,
                                      orderScaling]()
                {
                  ProcImpl::ProcComposition::ComponentList complist;
                  const double scale = di_scatknl->fraction();
                  auto sabdata = NCDI::extractSABDataFromDynInfo
                    ( di_scatknl, kernelOptions( di_scatknl, vdosluxCfg,
                                                 orderScaling ) );
                  if ( sabdata->boundXS() ) {
                    nc_assert( knllux >= 0 && knllux <= 6 );
                    //Effective temperature for the (default) SCT
                    //extension model, available when the kernel derives
                    //from a VDOS. Direct kernels provide none and fall
                    //back to the free-gas extender for now:
                    Optional<Temperature> teff
                      = NCDI::extractTeffFromDynInfo( di_scatknl );
                    auto sabext =
                      SAB::createSABExtendedWithCache(knllux, sabdata, teff,
                                                      di_scatknl->energyGrid());
                    auto scat = makeSO<SABScatter>(std::move(sabext),
                                                   sabdata->boundXS());
                    complist.emplace_back(scale,std::move(scat));
                  }
                  return complist;
                });
              }

            } else if (dynamic_cast<const DI_Sterile*>(di.get())) {
              continue;//just skip past sterile components
            } else if (dynamic_cast<const DI_FreeGas*>(di.get())) {
              components.add(makeSO<FreeGas>(info.getTemperature(), di->atomData()),di->fraction());
            } else {
              NCRYSTAL_THROW(LogicError,"Unsupported DynamicInfo entry encountered.");
            }
          }

        } else if ( inelas=="freegas" ) {
          for ( auto& e : info.getComposition() ) {
            components.add(makeSO<FreeGas>(info.getTemperature(), e.atom.data()),e.fraction);
          }

        } else {
          nc_assert_always(inelas=="vdosdebye");
          if ( !info.hasDebyeTemperature() )
            NCRYSTAL_THROW2(BadInput,"inelas="<<inelas
                            <<" mode requires specification of Debye"
                            " temperature");//TODO: This should be allowed also
                                            //for elements with actual VDOS
          if ( !info.isCrystalline() || !info.hasAtomInfo() )
            NCRYSTAL_THROW2(BadInput,"inelas="<<inelas
                            <<" mode requires crystalline material with"
                            " atomic information");

          //Average numbers of atoms (positions*occupancy), as in the
          //composition. Treated like the corresponding @DYNINFO entries of
          //type vdosdebye (grouped, or else separately below):
          const double ntot = info.getStructureInfo().n_atoms_average;
          DebyeGroups debyeGroups;
          for ( auto& ai : info.getAtomInfos() ) {
            nc_assert_always( ai.debyeTemp().has_value() );
            if ( ai.atomData().scatteringXS().dbl() > 0.0 )
              debyeGroups[{ ai.atomData().averageMassAMU().dbl(),
                            info.getTemperature().dbl() }]
                .push_back( { &ai, info.displayLabel( ai.atom().index ),
                              ai.averageNumberOfAtoms() / ntot,
                              ai.atomData().scatteringXS(),
                              ai.debyeTemp().value(),
                              shapesOfAtom( &ai, vdosluxCfg,
                                            ai.debyeTemp().value(),
                                            info.getTemperature() ) } );
          }
          const auto inDebyeGroup
            = addVDOSDebyeGroups( components, std::move( debyeGroups ),
                                  vdosluxCfg, knllux );
          for ( auto& ai_orig : info.getAtomInfos() ) {
            if ( inDebyeGroup.count( &ai_orig ) )
              continue;//handled above
            auto * ai_ptr = &ai_orig;
            components.addfct_cl([&info,ai_ptr,vdosluxCfg,knllux,ntot]()
            {
              ProcImpl::ProcComposition::ComponentList complist;
              auto& ai = *ai_ptr;
              nc_assert_always( ai.debyeTemp().has_value() );
              const auto shapes = shapesOfAtom( &ai, vdosluxCfg,
                                                ai.debyeTemp().value(),
                                                info.getTemperature() );
              auto sabdata =  NCDI::extractSABDataFromVDOSDebyeModel( ai.debyeTemp().value(),
                                                                      info.getTemperature(),
                                                                      ai.atomData().scatteringXS(),
                                                                      ai.atomData().averageMassAMU(),
                                                                      vdosluxCfg, true,
                                                                      shapes );
              const double scale = ai.averageNumberOfAtoms() / ntot;
              if ( knllux == -1 ) {
                //legacy:
                auto scathelper = SABLegacy::createScatterHelperWithCache( std::move(sabdata) );
                complist.emplace_back(scale,makeSO<SABLegacy::SABScatterLegacy>(std::move(scathelper)));
                return complist;
              }
              const auto teff
                = ( shapes.has_value()
                    ? NCDI::calcDebyeAxesEffectiveTemperature
                    ( NCDI::createDebyeAxes( ai.debyeTemp().value(),
                                             info.getTemperature(),
                                             ai.atomData().averageMassAMU(),
                                             shapes.value().shapes() ),
                      info.getTemperature() )
                    : NCDI::debyeEffectiveTemperature
                    ( ai.debyeTemp().value(), info.getTemperature() ) );
              auto sabext = SAB::createSABExtendedWithCache( knllux, sabdata,
                                                             teff, nullptr );
              complist.emplace_back(scale,makeSO<SABScatter>(std::move(sabext),
                                                             sabdata->boundXS()));
              return complist;
            });
          }
        }
      }

      //////////////////////////////////////////////////////////////////////////
      //Wrap it up and return:
      return components.finalise_scatter();
    }

  private:
    //Common analysis function shared between canCreateScatter and createScatter
    //methods.
    struct CfgAnalysis {
      bool able = true;
      std::string inelas;
    };
    CfgAnalysis analyseCfg( const FactImpl::ScatterRequest& cfg ) const {
      CfgAnalysis result;
      const Info& info = cfg.info();

      result.inelas = cfg.get_inelas();

      if ( result.inelas == "0" )
        return result;

      if ( isOneOf(result.inelas,"external","dyninfo","vdosdebye","freegas" ) ) {
        return result;
      }

      if (result.inelas!="auto") {
        //inelas mode not supported by this standard factory
        result.able = false;
        return result;
      }

      //Automatic selection requested.  Try to select in a way which respects
      //the behaviour outlined in ncmat_doc.md as well as respecting non-ncmat
      //sources of info (i.e. .nxs files might use external xs curves).

      if ( info.providesNonBraggXSects() ) {
        result.inelas = "external";//.nxs files end up here
        return result;
      }
      if ( info.hasDynamicInfo() ) {
        nc_assert( info.hasTemperature() );//guaranteed by InfoBuilder validation
        result.inelas = "dyninfo";//.ncmat files end up here
        return result;
      }
      if ( info.hasTemperature() ) {
        //No direct information provided about material dynamics available. If
        //Debye temperatures are available and the material could be a solid
        //(e.g. state of matter is solid or unknown, not explicitly
        //gas/liquid/...), we can in principle revert to a free-gas
        //model. However, a free-gas model accounts for the entire cross
        //section, and should usually not be combined with e.g. Bragg
        //diffraction. So we only add the free-gas modelling if there is no HKL
        //information available.
        const bool could_be_solid = ( info.stateOfMatter() == Info::StateOfMatter::Solid
                                      || info.stateOfMatter() == Info::StateOfMatter::Unknown );
        if ( could_be_solid && info.hasDebyeTemperature() ) {
          result.inelas = "vdosdebye";
        } else {
          result.inelas = info.hasHKLInfo() ? "0" : "freegas";
        }
        return result;
      }

      result.inelas = "0";
      return result;
    }

  };
}

//Finally, a function which can be used to enable the above factory. Note that
//this function is forward declared elsewhere or might be dynamically invoked
//(hence the C-mangling), and its name should not be changed just here:

extern "C" void NCRYSTAL_APPLY_C_NAMESPACE(register_stdscat_factory)()
{
  NC::FactImpl::registerFactory(NC::ncmake_unique<NC::StdScatFact>());
}
