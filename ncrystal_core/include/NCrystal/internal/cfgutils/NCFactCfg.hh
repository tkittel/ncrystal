#ifndef NCrystal_FactCfg_hh
#define NCrystal_FactCfg_hh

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

#include "NCrystal/internal/cfgutils/NCCfgVars.hh"

////////////////////////////////////////////////////////////////////////////////
// Helper classes for cfg-string variables provided by factories (see
// cfgVarPrefix() and cfgVarDefs() in NCFactImpl.hh). Each object defines one
// variable "<prefix>.<name>" (via def()), and reads its typed value from a
// request (InfoRequest for info factories, ScatterRequest for scatter
// factories, AbsorptionRequest for absorption factories). Example:
//
//   class MyFact final : public FactImpl::InfoFactory {
//     FactCfg::VarTemp m_t{ "myfact", "utemp", "Some temperature.",
//                           Temperature{300.0} };
//   public:
//     std::string cfgVarPrefix() const override { return "myfact"; }
//     FactCfg::VarDefList cfgVarDefs() const override
//     {
//       return { m_t.def() };
//     }
//     //... and in produce(..): Temperature t = m_t.get( request );
//   };
//
// Values are stored in a normalised form, exactly as for the built-in
// variables. Numbers are written with dbl2shortstr, and values with units keep
// the unit as typed, unless the bare number in the base unit is not longer.
// Temperatures are always converted to kelvin. E.g. "1.80 Aa" -> "1.8",
// "1nm" -> "10", "0.5deg" -> "0.5deg" and "20C" -> "293.15". Floating point
// values must be finite.
////////////////////////////////////////////////////////////////////////////////

namespace NCRYSTAL_NAMESPACE {

  namespace FactCfg {

    class NCRYSTAL_API VarBase {
    public:
      const VarDef& def() const noexcept { return m_def; }
      const std::string& fullName() const noexcept;

      //Normalised value, if set:
      template<class TRequest>
      Optional<std::string> getStr( const TRequest& ) const;

    protected:
      VarBase( VarDef&& );
      ~VarBase() = default;
      const Optional<std::string>& defaultStr() const;//normalised
      //Normalise and check a raw value (as in a cfg-string), throwing
      //BadInput if invalid (naming the variable without its prefix):
      std::string normaliseRaw( StrView ) const;
      //Normalised value, if set (refers to the data in the request):
      template<class TRequest>
      Optional<StrView> getSV( const TRequest& ) const;
    private:
      VarDef m_def;
      Optional<StrView> getSVImpl( const Cfg::CfgData&,
                                   const char * requestTypeName ) const;
    };

    namespace detail {
      template<class TDerived, class TValue>
      class VarTyped : public VarBase {
      public:
        //Value if set, otherwise the default value (if any):
        template<class TRequest>
        Optional<TValue> getOpt( const TRequest& ) const;

        //Same, but throws LogicError if neither set nor having a default:
        template<class TRequest>
        TValue get( const TRequest& ) const;

        //Value of a raw string, normalised and checked as in a cfg-string.
        //Not for cfg-string parsing, but for values from elsewhere (e.g. from
        //Python or command-line options), so errors name the variable
        //without its prefix (e.g. "remap" for "cif.remap"). Gives the default
        //value (if any) if raw has no value:
        Optional<TValue> directParse( StrView raw ) const;

      protected:
        using VarBase::VarBase;
      private:
        Optional<TValue> defaultValue() const;
      };
    }

    //Which ends of a [vmin,vmax] range are excluded:
    enum class Bounds { Closed, OpenMin, OpenMax, Open };

    //NB: The decode(..) methods below convert a normalised value (as stored
    //in cfg data) to the typed value, without normalising it again.

    //Accepts "true", "1", "false", "0":
    class NCRYSTAL_API VarBool final
      : public detail::VarTyped<VarBool,bool> {
    public:
      VarBool( std::string prefix, std::string name, std::string descr,
               Optional<bool> defaultValue );
      bool decode( StrView ) const;
    };

    //Integers in the range [vmin,vmax]:
    class NCRYSTAL_API VarInt final
      : public detail::VarTyped<VarInt,std::int64_t> {
    public:
      VarInt( std::string prefix, std::string name, std::string descr,
              Optional<std::int64_t> defaultValue,
              std::int64_t vmin = std::numeric_limits<std::int64_t>::lowest(),
              std::int64_t vmax = std::numeric_limits<std::int64_t>::max() );
      std::int64_t decode( StrView ) const;
    };

    //Floating point numbers (without units) in the range [vmin,vmax]:
    class NCRYSTAL_API VarDbl final
      : public detail::VarTyped<VarDbl,double> {
    public:
      VarDbl( std::string prefix, std::string name, std::string descr,
              Optional<double> defaultValue,
              double vmin = -kInfinity, double vmax = kInfinity,
              Bounds = Bounds::Closed );
      double decode( StrView ) const;
    };

    //Lengths in Aa, in the range [vmin,vmax] (units as for "dcutoff"):
    //FIXME: Revisit default units of lengths (VarLength versus
    //NeutronWavelength versus Length).
    class NCRYSTAL_API VarLength final
      : public detail::VarTyped<VarLength,double> {
    public:
      VarLength( std::string prefix, std::string name, std::string descr,
                 Optional<double> defaultValue,
                 double vmin = -kInfinity, double vmax = kInfinity,
                 Bounds = Bounds::Closed );
      double decode( StrView ) const;
    };

    //Angles in radians, in the range [vmin,vmax] (units as for "mos"):
    class NCRYSTAL_API VarAngle final
      : public detail::VarTyped<VarAngle,double> {
    public:
      VarAngle( std::string prefix, std::string name, std::string descr,
                Optional<double> defaultValue,
                double vmin = -kInfinity, double vmax = kInfinity,
                Bounds = Bounds::Closed );
      double decode( StrView ) const;
    };

    //Temperatures (units as for "temp"):
    class NCRYSTAL_API VarTemp final
      : public detail::VarTyped<VarTemp,Temperature> {
    public:
      VarTemp( std::string prefix, std::string name, std::string descr,
               Optional<Temperature> defaultValue );
      Temperature decode( StrView ) const;
    };

    //Pressures (Pa, hPa, mbar, kPa, bar, atm):
    class NCRYSTAL_API VarPressure final
      : public detail::VarTyped<VarPressure,Pressure> {
    public:
      VarPressure( std::string prefix, std::string name, std::string descr,
                   Optional<Pressure> defaultValue );
      Pressure decode( StrView ) const;
    };

    //Neutron energies (eV, neV, meV, keV, MeV, GeV):
    class NCRYSTAL_API VarEnergy final
      : public detail::VarTyped<VarEnergy,NeutronEnergy> {
    public:
      VarEnergy( std::string prefix, std::string name, std::string descr,
                 Optional<NeutronEnergy> defaultValue );
      NeutronEnergy decode( StrView ) const;
    };

    //Vectors, given as "x,y,z":
    class NCRYSTAL_API VarVector final
      : public detail::VarTyped<VarVector,ThreeVector> {
    public:
      VarVector( std::string prefix, std::string name, std::string descr,
                 Optional<ThreeVector> defaultValue );
      ThreeVector decode( StrView ) const;
    };

    //One of a fixed list of strings:
    class NCRYSTAL_API VarChoice final
      : public detail::VarTyped<VarChoice,std::string> {
    public:
      VarChoice( std::string prefix, std::string name, std::string descr,
                 VectS choices, Optional<std::string> defaultValue );
      std::string decode( StrView ) const;
    };

    //Any string (with surrounding whitespace removed):
    class NCRYSTAL_API VarStr final
      : public detail::VarTyped<VarStr,std::string> {
    public:
      VarStr( std::string prefix, std::string name, std::string descr,
              Optional<std::string> defaultValue );
      std::string decode( StrView ) const;
    };

    //Strings normalised with a custom function, which must return the
    //canonical form of a value (or throw BadInput):
    class NCRYSTAL_API VarCustom final
      : public detail::VarTyped<VarCustom,std::string> {
    public:
      using NormaliseFct = std::function<std::string(const std::string&)>;
      VarCustom( std::string prefix, std::string name, std::string descr,
                 Optional<std::string> defaultValue, NormaliseFct );
      std::string decode( StrView ) const;
    };

  }
}


////////////////////////////
// Inline implementations //
////////////////////////////

namespace NCRYSTAL_NAMESPACE {
  namespace FactCfg {
    template<class TRequest>
    inline Optional<StrView> VarBase::getSV( const TRequest& r ) const
    {
      return getSVImpl( r.rawCfgData(), TRequest::requestTypeName() );
    }
    template<class TRequest>
    inline Optional<std::string> VarBase::getStr( const TRequest& r ) const
    {
      auto sv = getSV( r );
      if ( !sv.has_value() )
        return NullOpt;
      return sv.value().to_string();
    }
    namespace detail {
      template<class TD, class TV>
      template<class TRequest>
      inline Optional<TV> VarTyped<TD,TV>::getOpt( const TRequest& r ) const
      {
        auto sv = getSV( r );
        if ( !sv.has_value() )
          return defaultValue();
        return static_cast<const TD&>(*this).decode( sv.value() );
      }
      template<class TD, class TV>
      inline Optional<TV> VarTyped<TD,TV>::defaultValue() const
      {
        const auto& dflt = defaultStr();
        if ( !dflt.has_value() )
          return NullOpt;
        return static_cast<const TD&>(*this).decode( StrView( dflt.value() ) );
      }
      template<class TD, class TV>
      inline Optional<TV> VarTyped<TD,TV>::directParse( StrView raw ) const
      {
        if ( !raw.has_value() )
          return defaultValue();
        const std::string norm = normaliseRaw( raw );
        return static_cast<const TD&>(*this).decode( StrView( norm ) );
      }
      template<class TD, class TV>
      template<class TRequest>
      inline TV VarTyped<TD,TV>::get( const TRequest& r ) const
      {
        auto v = getOpt( r );
        if ( !v.has_value() )
          NCRYSTAL_THROW2(LogicError,"Factory cfg-variable \""<<fullName()
                          <<"\" has no default value, use getOpt(..)");
        return std::move( v.value() );
      }
    }
  }
}

#endif
