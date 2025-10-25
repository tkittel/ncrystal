#ifndef NCrystal_CfgVars_hh
#define NCrystal_CfgVars_hh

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

#include "NCrystal/internal/cfgutils/NCCfgTypes.hh"
#include "NCrystal/internal/utils/NCAtomUtils.hh"

namespace NCRYSTAL_NAMESPACE {

  ///////////////////////////////////////////////////////////////////////////
  //                                                                       //
  // Definition of cfg-variables (for pseudo variables, see                //
  // NCCfgManip.cc).                                                       //
  //                                                                       //
  // NB: To add a new parameter xxx:                                       //
  //    1) Add a suitable vardef_xxx struct below.                         //
  //    2) Add it into the varlist array and VarId enum below.             //
  //    4) Add C++ interface methods for it in the NCCfgManip.hh file.     //
  //    5) Add it to suitable user-visible Cfg classes (e.g. NCMatCfg.hh,  //
  //       NCFactRequests.hh).                                             //
  ///////////////////////////////////////////////////////////////////////////

  namespace Cfg {

    struct vardef_temp final : public ValDbl<vardef_temp> {
      static constexpr auto name = "temp";
      static constexpr auto group = VarGroupId::Info;
      static constexpr auto description =
        "Temperature of material in Kelvin. The special value of -1.0"
        " implies 293.15K unless input data is only valid at a specific"
        " temperature, in which case that temperature is used instead.";
      static constexpr value_type default_value() { return -1.0; }
      using units = units_temperature;
      static double value_validate( double value )
      {
        value = units_temperature::rounded( value );
        if ( ! ( value == -1.0
                 || ( value >= Temperature::allowed_range.first
                      && value <= Temperature::allowed_range.second ) ) ) {
          //Fluff in the next lines is to force intel oneapi compiler to not
          //print negative zero with a minus sign.
          Temperature printval{value};
          if ( value == 0.0 && std::signbit(value) )
            printval = Temperature{0.0};
          NCRYSTAL_THROW2(BadInput,"Out of range temperature value "
                          <<printval
                          <<" provided for parameter \""<<name
                          <<"\" (valid temperatures must be in the range "
                          <<Temperature{Temperature::allowed_range.first}
                          <<" .. "
                          <<Temperature{Temperature::allowed_range.second}<<")"
                          );
        }
        return value;
      }
    };

    struct vardef_dcutoff final : public ValDbl<vardef_dcutoff> {
      static constexpr auto name = "dcutoff";
      static constexpr auto group = VarGroupId::Info;
      static constexpr auto description =
        "Crystal planes with d-spacing below this value will be ignored. The"
        " default value (0) implies that the actual value is to be"
        " automatically selected and will depend on the material and the"
        " elaslux parameter. Note that for backwards compatibility -1 is"
        " treated as 0 (for now).";
      static constexpr value_type default_value() { return 0.0; }
      using units = units_length;
      static double value_validate( double value )
      {
        //FIXME: Remove the -1->0 backwards compatibility before release.
        if ( value == -1.0 || value == 0.0 )
          return 0.0;//For backwards compatibility we map dcutoff=-1 to 0
        if ( !(value > 0.0) )
          NCRYSTAL_THROW2(BadInput,name<<" must be >=0.0");
        if ( !( value>=1e-3 && value<=1e5 ) )//nb: value==0.0 accepted above
          NCRYSTAL_THROW2(BadInput,name<<" must be 0 (for automatic selection), or in range [1e-3,1e5] (Aa)");
        return value;
      }
    };

    struct vardef_dcutoffup final : public ValDbl<vardef_dcutoffup> {
      static constexpr auto name = "dcutoffup";
      static constexpr auto group = VarGroupId::Info;
      static constexpr auto description = "Crystal planes with d-spacing above this value will be ignored.";
      static constexpr value_type default_value() { return kInfinity; }
      using units = units_length;
      static double value_validate( double value )
      {
        if ( !(value >= 0.0) )
          NCRYSTAL_THROW2(BadInput,name<<" must be >=0.0");
        return value;
      }
    };

    struct vardef_sccutoff final : public ValDbl<vardef_sccutoff> {
      static constexpr auto name = "sccutoff";
      static constexpr auto group = VarGroupId::ScatterExtra;
      static constexpr auto description =
        "Single-crystal modelling cutoff. Crystal planes with d-spacing below this"
        " value will be approximated as having infinite mosaicity (as in a powder)."
        " A value of 0 naturally disables this approximation entirely.";
      static constexpr value_type default_value() { return 0.4; }
      using units = units_length;
      static double value_validate( double value )
      {
        if ( ! (value >= 0.0) )
          NCRYSTAL_THROW2(BadInput,name<<" must be >=0.0");
        return value;
      }
    };

    struct vardef_mos final : public ValDbl<vardef_mos> {
      static constexpr auto name = "mos";
      static constexpr auto group = VarGroupId::ScatterExtra;
      static constexpr auto description =
        "Mosaic FWHM spread in mosaic single crystals. When mos is set, dir1 must also"
        " be provided."
        ;
      static constexpr NullOptType default_value() { return NullOpt; }//no default value!
      using units = units_angle;
      static double value_validate( double value )
      {
        if ( !( value > 0.0) || value > kPiHalf )
          NCRYSTAL_THROW2(BadInput,name<<" must be in range (0.0,pi/2]");
        return value;
      }
    };

    struct vardef_dir1 final : public ValOrientDir<vardef_dir1> {
      static constexpr auto name = "dir1";
      static constexpr auto group = VarGroupId::ScatterExtra;
      static constexpr auto description =
        "Primary orientation axis of a single crystal, specified by the direction of an"
        " axis in both the crystal frame (c1,c2,c3) and the lab frame (l1,l2,l3), using"
        " the format \"@crys:c1,c2,c3@lab:l1,l2,l3\". Here the crystal frame is Cartesian,"
        " with x along the lattice vector a, z along c*=cross(a,b), and y along"
        " cross(c*,a). Alternatively, the direction in the crystal can be given as the"
        " normal of an (hkl) plane, with \"@crys_hkl:h,k,l\", or as the lattice direction"
        " [uvw], i.e. along ua+vb+wc, with \"@crys_uvw:u,v,w\". When dir1 is set, mos must"
        " also be provided. And dir2 must be provided as well, unless lcaxis is along"
        " dir1."
        ;
      static constexpr NullOptType default_value() { return NullOpt; }//no default value!
    };

    struct vardef_dir2 final : public ValOrientDir<vardef_dir2> {
      static constexpr auto name = "dir2";
      static constexpr auto group = VarGroupId::ScatterExtra;
      static constexpr auto description =
        "Secondary orientation axis of a single crystal, which fixes the rotation of the"
        " crystal around dir1. The dir2 parameter is specified with the same syntax as"
        " dir1, or as \"arbitrary\". In general the opening angle between the dir1 and dir2"
        " vectors must be nonzero and identical in the crystal and lab frames, but a"
        " discrepancy up to the value of the dirtol parameter is allowed. In any case,"
        " the components of the dir2 vectors parallel to the dir1 vectors are ignored."
        " The value \"arbitrary\" can be used when any rotation of the crystal around dir1"
        " will do, in which case an unspecified (but deterministic) rotation is used. The"
        " dir2 parameter can be left out when lcaxis is along dir1. When dir2 is set, mos"
        " and dir1 must also be provided."
        ;
      static constexpr NullOptType default_value() { return NullOpt; }//no default value!
      static constexpr bool allow_arbitrary = true;
    };

    struct vardef_dirtol final : public ValDbl<vardef_dirtol> {
      static constexpr auto name = "dirtol";
      static constexpr auto group = VarGroupId::ScatterExtra;
      static constexpr auto description =
        "Tolerance parameter for the secondary direction of the single crystal orientation"
        " (see the dir2 parameter description for more information)."
        " A value of 180deg can be used to easily set up a single crystal monochromator"
        " where one is only interested in the primary direction."
        " When dirtol is set, dir1 must also be provided."
        ;
      static constexpr value_type default_value() { return 1e-4; }
      using units = units_angle;
      static double value_validate( double value )
      {
        if ( !(value>0.0 && value<=kPi ) )
          NCRYSTAL_THROW2(BadInput,name<<" must be in range (0.0,pi]");
        return value;
      }
    };

    struct vardef_mosprec final : public ValDbl<vardef_mosprec> {
      static constexpr auto name = "mosprec";
      static constexpr auto group = VarGroupId::ScatterExtra;
      static constexpr auto description = "Approximate relative numerical precision in implementation of mosaic model in single crystals.";
      static constexpr value_type default_value() { return 1e-3; }
      using units = units_purenumberonly;
      static double value_validate( double value )
      {
        if ( !(value>=1e-7) || value>1e-1 )
          NCRYSTAL_THROW2(BadInput,name<<" must be in range [1e-7,1e-1]");
        return value;
      }
    };

    struct vardef_rot final : public ValRot<vardef_rot> {
      static constexpr auto name = "rot";
      static constexpr auto group = VarGroupId::ScatterExtra;
      static constexpr auto description =
        "Rotation of the material around an axis in the lab frame, applied after the"
        " single crystal orientation (if any) has been determined by dir1 and the"
        " related parameters. This right-handed rotation is specified as the axis"
        " (a1,a2,a3) and an angle, using the format \"a1,a2,a3:angle\", with the angle"
        " in units of rad (the default), deg, arcmin, or arcsec. Thus,"
        " \"rot=0,1,0:30deg\" rotates the material 30 degrees around the y-axis. The rot"
        " parameter has no effect for materials which are not single crystals."
        ;
      //Update the description above if the angle units change:
      static_assert( constexpr_cstrequal( units_angle::units_descr,
                                          "rad [default], deg, arcmin, arcsec" ),
                     "" );
      static constexpr NullOptType default_value() { return NullOpt; }//no default value!
    };

    struct vardef_vdoslux final : public ValInt<vardef_vdoslux> {

      //NB: Keep this carefully synchronised with implementation in NCVDOSLux.cc

      //Values 0..6 select the VDOS expansion levels. Values 100..106 are
      //like 0..6 but without shortcuts (cf. VDOSLux).

      static constexpr auto name = "vdoslux";
      static constexpr auto group = VarGroupId::ScatterBase;
      static constexpr auto description =
        "Setting affecting \"luxury\" level when expanding phonon spectrums"
        " (VDOS) into scattering kernels. This impacts the precision of the"
        " resulting kernel, with implications for memory usage and"
        " initialisation time. Refer to the general description of luxury"
        " levels for the meaning of specific values 0-6. As a special case,"
        " adding 100 to the vdoslux level disables some approximations that"
        " are otherwise used to make materials of extreme complexity more"
        " manageable."
        ;
      static constexpr value_type default_value() { return 3; }
      static value_type value_validate( value_type value )
      {
        if ( !( ( 0 <= value && value <= 6 )
                || ( 100 <= value && value <= 106 ) ) ) {
          NCRYSTAL_THROW2(BadInput,name<<" must be an integral value"
                          " from 0 to 6 (or 100 to 106)");
        }
        return value;
      }
    };

    struct vardef_elaslux final : public ValInt<vardef_elaslux> {
      static constexpr auto name = "elaslux";
      static constexpr auto group = VarGroupId::Info;
      static constexpr auto description =
        "Setting affecting \"luxury\" level of elastic scattering models, with"
        " implications for precision, initialisation time and memory usage."
        " This currently only affects loading of Bragg reflection lists."
        " Refer to the general description of luxury levels for the meaning of"
        " specific values 0-6."
        ;
      static constexpr value_type default_value() { return 3; }
      static value_type value_validate( value_type value )
      {
        if ( ! ( value >= 0 && value <= 6 ) )
          NCRYSTAL_THROW2(BadInput,name<<" must be an integral value"
                          " from 0 to 6");
        return value;
      }
    };

    struct vardef_knllux final : public ValInt<vardef_knllux> {
      //Values 0..6 select the luxury level of the kernel processing.
      static constexpr auto name = "knllux";
      static constexpr auto group = VarGroupId::ScatterBase;
      static constexpr auto description =
        "Setting affecting \"luxury\" level when integrating and sampling"
        " inelastic scattering kernels. This impacts the precision of results,"
        " with implications for memory usage and initialisation time. Refer to"
        " the general description of luxury levels for the meaning of specific"
        " values 0-6."
        ;

      static constexpr value_type default_value() { return 3; }
      static value_type value_validate( value_type value )
      {
        if ( ! ( value >= 0 && value <= 6 ) )
          NCRYSTAL_THROW2(BadInput,name<<" must be an integral value"
                          " from 0 to 6");
        return value;
      }
    };

    struct vardef_lcaxis final : public ValLCAxis<vardef_lcaxis> {
      static constexpr auto name = "lcaxis";
      static constexpr auto group = VarGroupId::ScatterExtra;
      static constexpr auto description =
        "Symmetry axis of anisotropic layered crystals like pyrolytic graphite (PG),"
        " i.e. the axis around which the crystallites are uniformly rotated. The same"
        " model describes fibre textures (see dir1avg) and single crystals on a spinning"
        " sample holder (with the axis given in the lab frame). Given like \"0,0,1\" (or"
        " \"@crys:0,0,1\"), lcaxis is a Cartesian vector in the crystal frame (cf. the dir1"
        " parameter). The axis can also be the normal of an (hkl) plane"
        " (\"@crys_hkl:0,0,1\"), a lattice direction (\"@crys_uvw:0,0,1\"), a vector in the"
        " lab frame (\"@lab:0,1,0\"), or the crystal direction of dir1 (\"@dir1\")."
        " Specifying lcaxis along with an orientation (see the dir1 and dir2 parameters)"
        " will result in the appropriate anisotropic single crystal scatter model being"
        " used for Bragg diffraction. The dir2 parameter can be left out if the axis is a"
        " direction in the crystal which is parallel to that of dir1."
        ;
      static constexpr NullOptType default_value() { return NullOpt; }//no default value!
    };

    struct vardef_lcmode final : public ValInt<vardef_lcmode> {
      static constexpr auto name = "lcmode";
      static constexpr auto group = VarGroupId::ScatterExtra;
      static constexpr auto description =
        "Choose which modelling is used for layered crystals like PG"
        " (ignored unless lcaxis and an orientation are set, see the dir1 parameter)."
        " The default value 0"
        " enables the recommended model, which is both fast and"
        " accurate. A positive value N triggers a very slow but simple"
        " reference model, in which N crystallite orientations"
        " are sampled internally (the model is accurate only when N"
        " is very high). A negative value -N triggers a different (and"
        " multi-thread unsafe!) model in which each crossSection call"
        " triggers a new selection of N randomly oriented"
        " crystallites."
        ;
      static constexpr value_type default_value() { return 0; }
      static value_type value_validate( value_type value )
      {
        constexpr value_type a = 4000000000ll;
        constexpr value_type b = -a;
        if ( value < b || value > a )
          NCRYSTAL_THROW2(BadInput,name<<" must be an integral value from "<<b<<" to "<<a);
        return value;
      }
    };

    struct vardef_strain final : public ValDbl<vardef_strain> {
      static constexpr auto name = "strain";
      static constexpr auto group = VarGroupId::Info;
      static constexpr auto description =
        "Isotropic strain for a uniform expansion or contraction of crystal"
        " lattice vectors. If nonzero, crystal unit cell dimensions will be"
        " scaled with a factor of (1+strain), while keeping angles and"
        " relative atomic positions fixed.";
      static constexpr value_type default_value() { return 0.0; }
      using units = units_purenumberonly;
      static double value_validate( double value )
      {
        if ( !(value>=-0.5 && value <= 0.5) )
          NCRYSTAL_THROW2(BadInput,name<<" must be in the interval [-0.5,0.5]");
        return value ? value : 0.0;//no signed 0
      }
    };

    struct vardef_incoh_elas final : public ValBool<vardef_incoh_elas> {
      static constexpr auto name = "incoh_elas";
      static constexpr auto group = VarGroupId::ScatterBase;
      static constexpr auto description =
        "If enabled, incoherent elastic scattering"
        " components will be included for solid materials."
        ;
      static constexpr value_type default_value() { return true; }
    };

    struct vardef_coh_elas final : public ValBool<vardef_coh_elas> {
      static constexpr auto name = "coh_elas";
      static constexpr auto group = VarGroupId::ScatterBase;
      static constexpr auto description =
        "If enabled, coherent elastic components will be"
        " included for solid materials. In the case of crystalline"
        " materials this is essentially Bragg diffraction."
        ;
      static constexpr value_type default_value() { return true; }
    };

    struct vardef_sans final : public ValBool<vardef_sans> {
      static constexpr auto name = "sans";
      static constexpr auto group = VarGroupId::ScatterBase;
      static constexpr auto description =
        "Control presence of SANS models.  Note that this parameter"
        " is primarily added to support future developments."
        ;
      static constexpr value_type default_value() { return true; }
    };

    struct vardef_inelas final : public ValStr<vardef_inelas> {
      static constexpr auto name = "inelas";
      static constexpr auto group = VarGroupId::ScatterBase;
      static constexpr auto description =
        "Influence choice of inelastic scattering models. The default value"
        " of \"auto\" leaves the choice to the code, and values of \"none\","
        " \"0\", \"false\", or \"sterile\", all disable inelastic scattering. The"
        " standard scatter plugin currently supports"
        " additional values: \"external\", \"dyninfo\", \"vdosdebye\", and"
        " \"freegas\", and internally the \"auto\" mode will simply"
        " select the first possible of those in the listed order"
        " (falling back to \"none\" when nothing is possible). Note"
        " that \"external\" is only currently supported by .nxs files."
        " The \"dyninfo\" mode will simply base modelling on"
        " whatever dynamic information is available for each element"
        " in the input data. The \"vdosdebye\" and \"freegas\" modes"
        " overrides this, and force those models for all elements if"
        " possible (thus \"inelas=freegas;elas=0\" can be used to"
        " force a pure free-gas scattering model). The \"external\""
        " mode implies usage of an externally provided cross-section"
        " curve with an isotropic-elastic scattering model."
        ;
      static constexpr value_type default_value() { return StrView::make("auto"); }
      static Variant<StrView,std::string> str2val( StrView sv )
      {
        if (sv.empty()||!sv.contains_only("abcdefghijklmnopqrstuvwxyz_0123456789"))
          NCRYSTAL_THROW2(BadInput,"invalid value specified for parameter "<<name<<": \""<<sv<<"\"");
        nc_assert(sv.has_value());
        static constexpr auto sv_0 = StrView::make("0");
        if (isOneOf(sv,"none","0","sterile","false"))
          return sv_0;
        return sv;
      }
    };

    struct vardef_extn final : public ValKVMap<vardef_extn> {
      static constexpr auto name = "extn";
      static constexpr auto group = VarGroupId::ScatterExtra;
      static constexpr auto value_type_descr = "extinction parameters";

      static constexpr auto description =
        "Extinction (fixme)."
        ;

      static constexpr NullOptType default_value() { return NullOpt; }
      static void stream_tocfgstr( std::ostream&, const CfgKeyValMap& );
      //Override these two for custom features:
      static VarBuf from_str( VarId, StrView );
      static void asJSONObject( std::ostream&, const VarBuf& );
    };

    class FactNameRequest {
    public:
      //Book-keeping class, tracking requests for a specific named factory
      //and/or exclusion of a list of named factories.
      bool hasSpecificRequest() const noexcept { return !m_specific.empty(); }
      const std::string& specificRequest() const noexcept { return m_specific; }
      bool excludes( StrView fn ) const noexcept;
      std::string to_string() const;
      //For constructing new objects (throws BadInput errors in case of syntax issues):
      FactNameRequest withAdditionalExclude( StrView factname ) const;//just "notthis"
      FactNameRequest withNoSpecificRequest() const;//clears m_specific
      class Parser;
    private:
      FactNameRequest() = default;
      friend class Parser;
      //FactNameRequest( StrView );
      std::string m_specific;
      SmallVector_IC<std::string,2> m_excluded;//sorted list of excluded
    };

    class FactNameRequest::Parser {
      //Parses strings (primarily for scatfactory/absnfactory cfg parameters)
      //into the factory name itself plus a list of excluded factories.
      //
      //Factory names can be excluded by adding them with a "!" in front of
      //their name, and multiple entries can be added by separating them with an
      //"@" sign. However, at most one non-excluded entry can appear.
    public:
      static FactNameRequest doParse( StrView sv )
      {
        FactNameRequest res;
        auto checkValidFactoryName = []( StrView svn )
        {
          nc_assert(svn.trimmed() == svn);
          bool ok = !svn.empty();
          for ( auto& e : svn )
            if ( !isAlphaNumeric(e) && e!='_' && e!='-' )
              ok=false;
          if (!ok)
            NCRYSTAL_THROW2(BadInput,"Not a valid factory name: \""<<svn<<"\"");
        };

        //e.g. "myfact", or "myfact,!notthis,!notthiseither"
        for ( auto& e : sv.splitTrimmedNoEmpty('@') ) {
          if ( e.startswith('!') ) {
            auto exlname = e.substr(1).trimmed();
            checkValidFactoryName(exlname);
            if ( !res.excludes(exlname) )
              res.m_excluded.push_back(exlname.to_string());
          } else {
            checkValidFactoryName(e);
            if ( ! res.m_specific.empty() )
              NCRYSTAL_THROW2(BadInput,"Contains more than one (non-negated) entry (\""
                              <<res.m_specific<<"\" and \""<<e<<"\".");
            res.m_specific.assign(e.data_begin(),e.size());
          }
        }
        if ( !res.m_specific.empty() && res.excludes(res.m_specific) )
          NCRYSTAL_THROW2(BadInput,"The factory \""<<res.m_specific<<"\" is both specified"
                          " as being simultaneously required and excluded.");
        return res;
      }
    };

    struct vardef_infofactory final : public ValStr<vardef_infofactory> {
      static constexpr auto name = "infofactory";
      static constexpr auto group = VarGroupId::Info;
#ifdef ncrystal_detail_xxxfact_descr_helper
#  undef ncrystal_detail_xxxfact_descr_helper
#endif
#define ncrystal_detail_xxxfact_descr_helper(x)                         \
      "This parameter can be used by experts to bypass the usual"      \
      " factory selection logic for " x " objects."                     \
      " A factory can be selected by providing its name, or"            \
      " excluded by prefixing the name with \"!\". Multiple"            \
      " entries must be separated by an \"@\" sign (obviously at most"  \
      " one non-excluded entry can appear)."
      static constexpr auto description = ncrystal_detail_xxxfact_descr_helper("material Info");
      static constexpr value_type default_value() { return StrView::make(""); }
      static Variant<StrView,std::string> str2val( StrView sv ) {
        try {
          return FactNameRequest::Parser::doParse(sv).to_string();
        } catch (Error::BadInput&err) {
          NCRYSTAL_THROW2(BadInput,"Syntax error in "<<name<<" parameter. Error is: "<<err.what());
        }
      }
    };

    struct vardef_scatfactory final : public ValStr<vardef_scatfactory> {
      static constexpr auto name = "scatfactory";
      static constexpr auto group = VarGroupId::ScatterBase;
      static constexpr auto description = ncrystal_detail_xxxfact_descr_helper("Scatter");
      static constexpr value_type default_value() { return StrView::make(""); }
      static Variant<StrView,std::string> str2val( StrView sv ) {
        try {
          return FactNameRequest::Parser::doParse(sv).to_string();
        } catch (Error::BadInput&err) {
          NCRYSTAL_THROW2(BadInput,"Syntax error in "<<name<<" parameter. Error is: "<<err.what());
        }
      }
    };

    struct vardef_absnfactory final : public ValStr<vardef_absnfactory> {
      static constexpr auto name = "absnfactory";
      static constexpr auto group = VarGroupId::Absorption;
      static constexpr auto description = ncrystal_detail_xxxfact_descr_helper("Absorption");
      static constexpr value_type default_value() { return StrView::make(""); }
      static Variant<StrView,std::string> str2val( StrView sv ) {
        try {
          return FactNameRequest::Parser::doParse(sv).to_string();
        } catch (Error::BadInput&err) {
          NCRYSTAL_THROW2(BadInput,"Syntax error in "<<name<<" parameter. Error is: "<<err.what());
        }
      }
    };

    struct vardef_atomdb final : public ValStr<vardef_atomdb> {
      static constexpr auto name = "atomdb";
      static constexpr auto group = VarGroupId::Info;
      static constexpr auto description =
        "Modify atomic definitions if supported"
        " (in practice this is unlikely to be supported by anything"
        " except NCMAT data). The string must follow a syntax"
        " identical to that used in @ATOMDB sections of NCMAT file"
        " (cf. https://github.com/mctools/ncrystal/wiki/NCMAT-format),"
        " with a few exceptions explained here:"
        " First of all, colons (':') are interpreted as whitespace characters,"
        " which might occasionally be useful (e.g. on the command line). Next,"
        " '@' characters play the role of line separators. Finally,"
        " when used with an NCMAT file that already includes an"
        " internal @ATOMDB section, the effect will essentially be to"
        " combine the two sections by appending the atomdb lines from"
        " this cfg parameter to the lines already present in the input"
        " data. The exception is the case where the cfg parameter"
        " contains an initial line with the single word \"nodefaults\""
        " the effect of which will always be the same as if it was"
        " placed on the very first line in the @ATOMDB section"
        " (i.e. NCrystal's internal database of elements and isotopes"
        " will be ignored)."
        ;

      static constexpr value_type default_value() { return StrView::make(""); }
      static Variant<StrView,std::string> str2val( StrView sv )
      {
        //Split lines on @, replace ':' with space, normalise space in each line and throw away the space there.
        std::string result;
        for ( auto& line_sv : sv.splitTrimmedNoEmpty('@') ) {
          auto line = line_sv.to_string();
          strreplace(line,":"," ");//support ':' as ' '
          auto parts = StrView(line).split();
          if ( parts.empty() )
            continue;
          auto part_joined = joinstr(parts,StrView::make(":"));
          try {
            validateAtomDBLine( split2(part_joined,0,':') );
          } catch (Error::BadInput&e) {
            NCRYSTAL_THROW2(BadInput,"Invalid entry in "<<name<<" cfg parameter in the line: \""
                            <<part_joined<<"\". Error is: "<<e.what());
          }
          if ( part_joined == "nodefaults" && !result.empty() )
            NCRYSTAL_THROW2(BadInput,"Invalid entry in "<<name<<" cfg parameter (\"nodefaults\" must be the first line).");
          if ( !result.empty() )
            result += '@';
          result.append(part_joined.data(),part_joined.size());
        }
        return result;
      }
    };

    static constexpr VarInfo varlist[] = {
      make_varinfo<vardef_absnfactory>(),
      make_varinfo<vardef_atomdb>(),
      make_varinfo<vardef_coh_elas>(),
      make_varinfo<vardef_dcutoff>(),
      make_varinfo<vardef_dcutoffup>(),
      make_varinfo<vardef_dir1>(),
      make_varinfo<vardef_dir2>(),
      make_varinfo<vardef_dirtol>(),
      make_varinfo<vardef_elaslux>(),
      make_varinfo<vardef_extn>(),
      make_varinfo<vardef_incoh_elas>(),
      make_varinfo<vardef_inelas>(),
      make_varinfo<vardef_infofactory>(),
      make_varinfo<vardef_knllux>(),
      make_varinfo<vardef_lcaxis>(),
      make_varinfo<vardef_lcmode>(),
      make_varinfo<vardef_mos>(),
      make_varinfo<vardef_mosprec>(),
      make_varinfo<vardef_rot>(),
      make_varinfo<vardef_sans>(),
      make_varinfo<vardef_scatfactory>(),
      make_varinfo<vardef_sccutoff>(),
      make_varinfo<vardef_strain>(),
      make_varinfo<vardef_temp>(),
      make_varinfo<vardef_vdoslux>()
    };

    inline constexpr unsigned constexpr_varName2Idx( const char * name )
    {
      return constexpr_name2Idx( varlist, name );
    }

    enum class detail::VarId : std::uint32_t {
      temp    = constexpr_varName2Idx("temp"),
      sccutoff = constexpr_varName2Idx("sccutoff"),
      dcutoff = constexpr_varName2Idx("dcutoff"),
      dcutoffup = constexpr_varName2Idx("dcutoffup"),
      dirtol = constexpr_varName2Idx("dirtol"),
      extn = constexpr_varName2Idx("extn"),
      mosprec = constexpr_varName2Idx("mosprec"),
      vdoslux = constexpr_varName2Idx("vdoslux"),
      knllux = constexpr_varName2Idx("knllux"),
      elaslux = constexpr_varName2Idx("elaslux"),
      lcmode = constexpr_varName2Idx("lcmode"),
      lcaxis = constexpr_varName2Idx("lcaxis"),
      mos = constexpr_varName2Idx("mos"),
      dir1 = constexpr_varName2Idx("dir1"),
      dir2 = constexpr_varName2Idx("dir2"),
      rot = constexpr_varName2Idx("rot"),
      strain = constexpr_varName2Idx("strain"),
      sans = constexpr_varName2Idx("sans"),
      incoh_elas = constexpr_varName2Idx("incoh_elas"),
      inelas = constexpr_varName2Idx("inelas"),
      coh_elas = constexpr_varName2Idx("coh_elas"),
      atomdb = constexpr_varName2Idx("atomdb"),
      infofactory = constexpr_varName2Idx("infofactory"),
      scatfactory = constexpr_varName2Idx("scatfactory"),
      absnfactory = constexpr_varName2Idx("absnfactory")
    };

    //The "luxury" variables, which take the same levels, and which the "lux"
    //pseudo parameter sets all at once (written back as "lux=N" where
    //possible by CfgManip::stream). The order vaguely reflects the processing
    //order:
    constexpr VarId luxvars[] = { VarId::elaslux,
                                  VarId::vdoslux,
                                  VarId::knllux };
    constexpr int luxvars_default_level = 3;

    //The levels of the luxvars, for documentation and UIs:
    struct LuxLevel {
      int lvl;
      StrView precision_descr;
      StrView cost_descr;
      bool is_generaluser;//false if not intended for general usage
    };
    constexpr LuxLevel luxvars_levels[] = {
      { 0, StrView::make("Useless"), StrView::make("Negligible"), false },
      { 1, StrView::make("Crude"), StrView::make("Very low"), true },
      { 2, StrView::make("Decent"), StrView::make("Somewhat lower"), true },
      { 3, StrView::make("Good"), StrView::make("Reasonable"), true },
      { 4, StrView::make("Very good"), StrView::make("Somewhat higher"), true },
      { 5, StrView::make("Excellent"), StrView::make("High"), true },
      { 6, StrView::make("Overkill"), StrView::make("Impractical"), false },
    };
    constexpr auto luxvars_intro = StrView::make(
      "Several \"luxury\" parameters are used to easily control the tradeoff"
      " between precision and computational cost of different parts of the"
      " physics modelling. They all take the same levels, and the lux pseudo"
      " parameter can be used to modify all of them at once." );
    constexpr auto luxvars_generalremark = StrView::make(
      "General safe recommendation for most users is to leave it at the"
      " default setting of 3, and only when needed adjust it by one or two"
      " levels." );
    //Ending the description of each of the luxvars (checked by a test):
    constexpr auto luxvars_reference_sentence = StrView::make(
      "Refer to the general description of luxury levels for the meaning of"
      " specific values 0-6." );

    //Stream luxvars_levels as a JSON list of dicts with keys "lvl",
    //"precision_descr", "cost_descr" and "is_generaluser":
    void streamLuxLevelsJSON( std::ostream& );

    constexpr VarId constexpr_varIdFromName( const char * );
    constexpr VarGroupId varGroup( VarId ) ncnoexceptndebug;
    constexpr const char * varName( VarId ) ncnoexceptndebug;
    constexpr const VarInfo& varInfo( VarId ) ncnoexceptndebug;
    //Factory variables are only known once their factories are registered
    //(callers must ensure plugins are loaded, cfgutils does not):
    Optional<VarId> varIdFromName( StrView name );//also factory variables


    //Factory cfg-variables ("<prefix>.<name>", see NCFactCfg.hh) get VarId
    //values from factVarIdOffset and up, so they always come after the
    //built-in ones in CfgData objects:
    constexpr std::uint32_t factVarIdOffset = 0x10000;
    constexpr bool isFactVarId( VarId ) noexcept;
    namespace detail {
      const VarInfo& factVarInfo( VarId ) ncnoexceptndebug;//in NCFactCfg.cc
    }

    enum class CfgVarListMode { TXT_SHORT, TXT_FULL, JSON };
    //Includes factory variables of registered factories (see varIdFromName):
    void dumpCfgVarList( std::ostream&,
                         CfgVarListMode,
                         const char * line_prefix = "" );
  }
}


////////////////////////////
// Inline implementations //
////////////////////////////

namespace NCRYSTAL_NAMESPACE {
  namespace Cfg {

    inline constexpr VarId constexpr_varIdFromName( const char * name )
    {
      return static_cast<VarId>(constexpr_varName2Idx(name));
    }

    inline constexpr bool isFactVarId( VarId varid ) noexcept
    {
      return enumAsInt(varid) >= factVarIdOffset;
    }

    inline constexpr const VarInfo& varInfo( VarId varid ) ncnoexceptndebug {
      return ( isFactVarId(varid)
               ? detail::factVarInfo(varid)
               : varlist[enumAsInt(varid)] );
    }

    inline constexpr VarGroupId varGroup( VarId varid ) ncnoexceptndebug
    {
      return varInfo(varid).groupId();
    }

    inline constexpr const char * varName( VarId varid ) ncnoexceptndebug
    {
      return varInfo(varid).name();
    }

    inline bool FactNameRequest::excludes( StrView fn ) const noexcept
    {
      //tiny, just do linear search:
      for ( auto& e : m_excluded )
        if ( fn == e )
          return true;
      return false;
    }

    inline FactNameRequest FactNameRequest::withAdditionalExclude( StrView factname ) const
    {
      if ( excludes( factname ) )
        return *this;
      FactNameRequest res( *this );
      res.m_excluded.emplace_back( factname.to_string() );
      return res;
    }

    inline FactNameRequest FactNameRequest::withNoSpecificRequest() const
    {
      FactNameRequest res;
      res.m_excluded = m_excluded;
      return res;
    }
  }
}

#endif
