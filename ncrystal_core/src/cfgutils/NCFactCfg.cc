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

#include "NCrystal/internal/cfgutils/NCFactCfg.hh"
#include "NCrystal/internal/cfgutils/NCCfgManip.hh"
#include "NCrystal/internal/utils/NCString.hh"
#include "NCFactCfgImpl.hh"
#include <atomic>

namespace NC = NCrystal;
namespace NCFC = NCrystal::FactCfg;

////////////////////////////////////////////////////////////////////////////////
// Variable definitions and the registry of variables.

namespace NCRYSTAL_NAMESPACE {
  namespace FactCfg {

    namespace detail {
      struct VarDefData {
        std::string prefix, name, fullname, description;
        Optional<std::string> defaultValue;//normalised
        //Return canonical form of a value, or throw BadInput (with errors
        //naming the parameter by the first argument):
        std::function<std::string(const std::string&,
                                  const std::string&)> normalise;
        //Optional, stream normalised value as JSON (default: JSON string):
        std::function<void(std::ostream&,const std::string&)> streamJSON;
        //For documentation (units fields may be empty):
        std::string valueTypeDescr, unitsDescr, actualUnit;
        //The only field set after creation, by registerFactoryVars. That
        //happens before the factory is added to its database, whose mutex
        //then orders it before any reads (from requests to the factory):
        mutable Optional<Cfg::VarId> varid;
      };
    }

    //Only class which can create VarDef objects or access their data (friend
    //of VarDef):
    class VarDefAccess {
    public:
      using DataPtr = shared_obj<const detail::VarDefData>;
      static VarDef create( detail::VarDefData&& d )
      {
        return VarDef( makeSO<const detail::VarDefData>( std::move(d) ) );
      }
      static const DataPtr& data( const VarDef& d ) { return d.m_data; }
    };

    namespace {

      struct VarEntry final : private NoCopyMove {
        VarDefAccess::DataPtr data;
        std::uint16_t prefixIdx;
        Cfg::VarInfo varinfo;//NB: must come last (refers to the strings above)
        VarEntry( Cfg::VarGroupId, std::uint16_t, VarDefAccess::DataPtr );
      };

      constexpr std::uint32_t nmax_vars = 1024;

      struct PrefixEntry {
        std::string prefix, factoryDescr;
      };

      struct Registry {
        //Entries are never removed, and readers access them without locking:
        std::mutex mtx;//for registration and the prefix list
        SmallVector<std::unique_ptr<const VarEntry>,16> owned;
        SmallVector<PrefixEntry,8> prefixes;
        std::array<std::atomic<const VarEntry*>,nmax_vars> entries{};
        std::atomic<std::uint32_t> count{0};
      };

      Registry& registry()
      {
        static Registry reg;
        return reg;
      }

      const VarEntry& varEntry( Cfg::VarId varid )
      {
        auto& reg = registry();
        nc_assert( Cfg::isFactVarId(varid) );
        const std::uint32_t idx = enumAsInt(varid) - Cfg::factVarIdOffset;
        nc_assert( idx < reg.count.load(std::memory_order_acquire) );
        return *reg.entries[idx].load(std::memory_order_acquire);
      }

      //Errors name the parameter by fullname (which is the short name for
      //values not from cfg-strings):
      std::string normaliseChecked( const std::string& fullname,
                                    const detail::VarDefData& d, StrView sv )
      {
        Cfg::standardInputStrSanityCheck( fullname.c_str(), sv );
        std::string val = d.normalise( fullname, sv.to_string() );
        auto badchar = findForbiddenChar( val,
                                          Cfg::forbidden_chars_value_strreps,
                                          ExtraForbidOpt::RequireSimpleASCII );
        if ( badchar.has_value() )
          NCRYSTAL_THROW2(LogicError,"Normalised value of parameter \""
                          <<fullname<<"\" has forbidden "<<badchar.value()
                          <<" character.");
        if ( StrView( val ).trimmed().size() != val.size() )
          NCRYSTAL_THROW2(LogicError,"Normalised value of parameter \""
                          <<fullname<<"\" has surrounding whitespace.");
        return val;
      }

      Cfg::VarBuf varFromStr( Cfg::VarId varid, StrView sv )
      {
        auto& e = varEntry( varid );
        auto val = normaliseChecked( e.data->fullname, *e.data, sv );
        return Cfg::VarBuf( val.c_str(), val.size() + 1, varid );//+1 for \0
      }

      void varStream( std::ostream& os, const Cfg::VarBuf& buf )
      {
        os << buf.data();
      }

      int varCmp( const Cfg::VarBuf& a, const Cfg::VarBuf& b )
      {
        return std::strcmp( a.data(), b.data() );
      }

      void varJSON( std::ostream& os, const Cfg::VarBuf& buf )
      {
        detail::streamValueJSON( static_cast<Cfg::VarId>( buf.metaData() ),
                                 os, std::string( buf.data() ) );
      }

      //Docs callbacks of the VarInfo objects (not performance critical):
      Cfg::VarId varIdOf( const Cfg::VarInfo& vi )
      {
        auto varid = detail::varIdFromName( vi.nameSV() );
        nc_assert_always( varid.has_value() );
        return varid.value();
      }

      void varStreamDefault( std::ostream& os, const Cfg::VarInfo& vi )
      {
        os << varEntry( varIdOf( vi ) ).data->defaultValue.value();
      }

      void varStreamDefaultJSON( std::ostream& os, const Cfg::VarInfo& vi )
      {
        const auto varid = varIdOf( vi );
        detail::streamValueJSON( varid, os,
                                 varEntry( varid ).data->defaultValue.value() );
      }

      void varStreamUnits( std::ostream& os, const Cfg::VarInfo& vi )
      {
        os << varEntry( varIdOf( vi ) ).data->unitsDescr;
      }

      VarEntry::VarEntry( Cfg::VarGroupId gr, std::uint16_t pidx,
                          VarDefAccess::DataPtr d )
        : data( std::move(d) ),
          prefixIdx( pidx ),
          varinfo( varFromStr, varStream, varCmp, gr,
                   data->fullname.c_str(), data->description.c_str(),
                   ( data->defaultValue.has_value()
                     ? varStreamDefault : nullptr ),
                   ( data->defaultValue.has_value()
                     ? varStreamDefaultJSON : nullptr ),
                   ( data->unitsDescr.empty() ? nullptr : varStreamUnits ),
                   ( data->actualUnit.empty()
                     ? nullptr : data->actualUnit.c_str() ),
                   data->valueTypeDescr.c_str(), varJSON )
      {
      }

      bool isValidName( StrView sv )
      {
        //[a-z][a-z0-9_]{2,15}
        if ( sv.size() < 3 || sv.size() > 16 )
          return false;
        if ( !( sv[0] >= 'a' && sv[0] <= 'z' ) )
          return false;
        for ( auto c : sv )
          if ( !( ( c >= 'a' && c <= 'z' ) || ( c >= '0' && c <= '9' )
                  || c == '_' ) )
            return false;
        return true;
      }

      const char * groupFactoryType( Cfg::VarGroupId gr )
      {
        switch ( gr ) {
        case Cfg::VarGroupId::Info: return "Info";
        case Cfg::VarGroupId::ScatterBase: return "Scatter";
        case Cfg::VarGroupId::ScatterExtra: return "Scatter";
        case Cfg::VarGroupId::Absorption: return "Absorption";
        };
        nc_assert_always(false);
        return "";
      }
    }
  }
}

const NC::Cfg::VarInfo& NC::Cfg::detail::factVarInfo( VarId varid ) ncnoexceptndebug
{
  return FactCfg::varEntry( varid ).varinfo;
}

namespace NCRYSTAL_NAMESPACE {
  namespace FactCfg {
    namespace detail {

      //Called by FactImpl::registerFactory (NCFactImpl.cc, which has a
      //matching declaration) for factories with cfg-variables:
      void registerFactoryVars( Cfg::VarGroupId varGroup,
                                std::string factName,
                                std::string varPrefix,
                                VarDefList varDefs );

      //Called by the MatCfg-based FactImpl::createXXX functions (NCFactImpl.cc,
      //which has a matching declaration):
      using PrefixIdxList = SmallVector<std::uint16_t,4>;
      void checkUnusedVars( Span<const Cfg::CfgData* const> cfgDatas,
                            const std::function<PrefixIdxList(std::size_t)>&
                            getUsed );
      Optional<std::uint16_t> factVarPrefixIdx( const Cfg::CfgData&,
                                                StrView prefix );
    }
  }
}

void NCFC::detail::registerFactoryVars( Cfg::VarGroupId varGroup,
                                        std::string factName,
                                        std::string varPrefix,
                                        VarDefList varDefs )
{
  std::string factoryDescr = ( std::string( groupFactoryType( varGroup ) )
                               + " factory \"" + factName + "\"" );
  auto err_intro = [&factoryDescr]()
  {
    return std::string("Invalid cfg-variables provided by ") + factoryDescr;
  };
  if ( !isValidName( varPrefix ) )
    NCRYSTAL_THROW2(BadInput,err_intro()<<": invalid prefix \""<<varPrefix
                    <<"\" (must match [a-z][a-z0-9_]{2,15}).");
  VectS names;
  names.reserve( varDefs.size() );
  for ( auto& def : varDefs ) {
    auto& d = *VarDefAccess::data( def );
    if ( d.prefix != varPrefix )
      NCRYSTAL_THROW2(BadInput,err_intro()<<": variable \""<<d.prefix<<'.'
                      <<d.name<<"\" does not have the prefix \""
                      <<varPrefix<<"\".");
    if ( !isValidName( d.name ) )
      NCRYSTAL_THROW2(BadInput,err_intro()<<": invalid variable name \""
                      <<d.name<<"\" (must match [a-z][a-z0-9_]{2,15}).");
    if ( d.description.empty() )
      NCRYSTAL_THROW2(BadInput,err_intro()<<": variable \""<<d.name
                      <<"\" lacks a description.");
    names.push_back( d.name );
  }
  std::sort( names.begin(), names.end() );
  if ( std::adjacent_find( names.begin(), names.end() ) != names.end() )
    NCRYSTAL_THROW2(BadInput,err_intro()<<": duplicate variable names.");

  auto& reg = registry();
  NCRYSTAL_LOCK_GUARD(reg.mtx);
  for ( auto& p : reg.prefixes )
    if ( p.prefix == varPrefix )
      NCRYSTAL_THROW2(BadInput,err_intro()<<": the prefix \""<<varPrefix
                      <<"\" is already in use by "<<p.factoryDescr<<".");
  const std::uint32_t n0 = reg.count.load(std::memory_order_acquire);
  if ( n0 + varDefs.size() > nmax_vars
       || reg.prefixes.size() >= std::numeric_limits<std::uint16_t>::max() )
    NCRYSTAL_THROW2(BadInput,err_intro()<<": too many factory cfg-variables.");
  const auto pidx = static_cast<std::uint16_t>( reg.prefixes.size() );
  //Create all entries first (normalising defaults might throw):
  SmallVector<std::unique_ptr<const VarEntry>,16> newentries;
  for ( auto& def : varDefs ) {
    auto& dataptr = VarDefAccess::data( def );
    newentries.push_back( ncmake_unique<const VarEntry>( varGroup, pidx,
                                                         dataptr ) );
  }
  reg.prefixes.push_back( PrefixEntry{ std::move(varPrefix),
                                       std::move(factoryDescr) } );
  std::uint32_t n = n0;
  for ( auto& e : newentries ) {
    e->data->varid = static_cast<Cfg::VarId>( Cfg::factVarIdOffset + n );
    reg.owned.push_back( std::move(e) );
    reg.entries[n++].store( reg.owned.back().get(), std::memory_order_release );
  }
  reg.count.store( n, std::memory_order_release );
}

void NCFC::detail::checkUnusedVars(
  Span<const Cfg::CfgData* const> cfgDatas,
  const std::function<PrefixIdxList(std::size_t)>& getUsed )
{
  //cfgDatas has one entry per phase. getUsed(i) gives the prefixes used by
  //phase i, and getUsed(cfgDatas.size()) those used by any phase. Variables
  //with the same value in all phases (e.g. given at the top level of a
  //multiphase cfg-string) are checked against the latter:
  using Cfg::CfgManip;
  const auto n = cfgDatas.size();
  SmallVector<Optional<PrefixIdxList>,4> used;
  used.resize( n + 1 );
  for ( auto i : ncrange( n ) ) {
    auto& data = *cfgDatas[i];
    if ( !CfgManip::hasFactVars( data ) )
      continue;//usual case
    for ( auto varid : CfgManip::factVarIds( data ) ) {
      if ( Cfg::varGroup( varid ) != Cfg::VarGroupId::Info )
        continue;//only checked for Info variables
      const bool common = std::all_of( cfgDatas.begin(), cfgDatas.end(),
                                       [&data,varid]( const Cfg::CfgData* o )
                                       {
                                         return CfgManip::hasSameValue( data,
                                                                        *o,
                                                                        varid );
                                       } );
      const std::size_t iu = common ? n : i;
      if ( !used[iu].has_value() )
        used[iu] = getUsed( iu );
      auto& e = varEntry( varid );
      auto& u = used[iu].value();
      if ( std::find( u.begin(), u.end(), e.prefixIdx ) == u.end() )
        NCRYSTAL_THROW2(BadInput,"Parameter \""<<e.data->fullname<<"\" was not"
                        " used, since the factory providing parameters with"
                        " the prefix \""<<e.data->prefix<<"\" did not take"
                        " part in loading the "
                        <<( common ? "material" : "phase" )<<".");
    }
  }
}

NC::Optional<std::uint16_t>
NCFC::detail::factVarPrefixIdx( const Cfg::CfgData& data, StrView prefix )
{
  //Index of the prefix, if data has any variables with that prefix:
  for ( auto varid : Cfg::CfgManip::factVarIds( data ) ) {
    auto& e = varEntry( varid );
    if ( StrView( e.data->prefix ) == prefix )
      return e.prefixIdx;
  }
  return NullOpt;
}

NC::Optional<NC::Cfg::VarId> NCFC::detail::varIdFromName( StrView fullname )
{
  auto& reg = registry();
  const std::uint32_t n = reg.count.load(std::memory_order_acquire);
  for ( auto i : ncrange( n ) ) {
    auto e = reg.entries[i].load(std::memory_order_acquire);
    if ( StrView( e->data->fullname ) == fullname )
      return static_cast<Cfg::VarId>( Cfg::factVarIdOffset + i );
  }
  return NullOpt;
}

NC::VectS NCFC::detail::varNamesWithPrefix( StrView prefix )
{
  VectS res;
  auto& reg = registry();
  const std::uint32_t n = reg.count.load(std::memory_order_acquire);
  for ( auto i : ncrange( n ) ) {
    auto e = reg.entries[i].load(std::memory_order_acquire);
    if ( StrView( e->data->prefix ) == prefix )
      res.push_back( e->data->name );
  }
  std::sort( res.begin(), res.end() );
  return res;
}

NC::SmallVector<NC::Cfg::VarId,16> NCFC::detail::allVarIdsSortedByName()
{
  SmallVector<Cfg::VarId,16> res;
  auto& reg = registry();
  const std::uint32_t n = reg.count.load(std::memory_order_acquire);
  for ( auto i : ncrange( n ) )
    res.push_back( static_cast<Cfg::VarId>( Cfg::factVarIdOffset + i ) );
  std::sort( res.begin(), res.end(),
             []( Cfg::VarId a, Cfg::VarId b )
             { return ( varEntry(a).data->fullname
                        < varEntry(b).data->fullname ); } );
  return res;
}

const NC::Optional<std::string>& NCFC::detail::defaultValue( Cfg::VarId varid )
{
  return varEntry( varid ).data->defaultValue;
}

void NCFC::detail::streamValueJSON( Cfg::VarId varid, std::ostream& os,
                                    const std::string& normalised )
{
  auto& e = varEntry( varid );
  if ( e.data->streamJSON )
    e.data->streamJSON( os, normalised );
  else
    streamJSON( os, normalised );
}

NC::SmallVector<NCFC::detail::VarDocGroup,4> NCFC::detail::docs()
{
  SmallVector<VarDocGroup,4> res;
  auto& reg = registry();
  NCRYSTAL_LOCK_GUARD(reg.mtx);
  const std::uint32_t n = reg.count.load(std::memory_order_acquire);
  for ( auto ip : ncrange( reg.prefixes.size() ) ) {
    const auto& p = reg.prefixes[ip];
    VarDocGroup gr{ p.prefix, p.factoryDescr, {} };
    for ( auto i : ncrange( n ) ) {
      auto e = reg.entries[i].load(std::memory_order_acquire);
      if ( e->prefixIdx != ip )
        continue;
      const auto varid = static_cast<Cfg::VarId>( Cfg::factVarIdOffset + i );
      gr.vars.push_back( VarDoc{ varid, StrView( e->data->fullname ) } );
    }
    std::sort( gr.vars.begin(), gr.vars.end(),
               []( const VarDoc& a, const VarDoc& b )
               { return a.name < b.name; } );
    res.push_back( std::move(gr) );
  }
  std::sort( res.begin(), res.end(),
             []( const VarDocGroup& a, const VarDocGroup& b )
             { return a.prefix < b.prefix; } );
  return res;
}

////////////////////////////////////////////////////////////////////////////////
// Helper classes.

namespace NCRYSTAL_NAMESPACE {
  namespace FactCfg {
    namespace {

      using NormFct = std::function<std::string(const std::string&,
                                                const std::string&)>;
      using JSONFct = std::function<void(std::ostream&,const std::string&)>;

      std::string fullName( const std::string& prefix, const std::string& name )
      {
        return prefix + '.' + name;
      }

      [[noreturn]] void throwInvalidValue( const std::string& fullname,
                                           const std::string& val,
                                           const std::string& extra = {} )
      {
        NCRYSTAL_THROW2(BadInput,"Invalid value \""<<val
                        <<"\" provided for parameter \""<<fullname<<"\""
                        <<(extra.empty()?"":" (")<<extra
                        <<(extra.empty()?"":")"));
      }

      //Create the VarDef (normalising the default value):
      VarDef createDef( const std::string& prefix, const std::string& name,
                        std::string&& descr, std::string vtd, NormFct normfct,
                        Optional<std::string> defval_raw,
                        JSONFct json = nullptr,
                        std::string unitsDescr = {},
                        std::string actualUnit = {} )
      {
        detail::VarDefData d;
        d.prefix = prefix;
        d.name = name;
        d.fullname = fullName( prefix, name );
        d.description = std::move(descr);
        d.valueTypeDescr = std::move(vtd);
        d.unitsDescr = std::move(unitsDescr);
        d.actualUnit = std::move(actualUnit);
        d.normalise = std::move(normfct);
        d.streamJSON = std::move(json);
        if ( defval_raw.has_value() ) {
          //Normalise and check once here, also that normalisation is
          //idempotent (toStrCfg round trips rely on it):
          const auto& fn = d.fullname;
          std::string v, v2;
          try {
            v = normaliseChecked( fn, d, defval_raw.value() );
            v2 = normaliseChecked( fn, d, v );
          } catch ( Error::BadInput& e ) {
            //A bad default is a programming error, not a user input error:
            NCRYSTAL_THROW2(LogicError,"Invalid default value for parameter \""
                            <<fn<<"\": "<<e.what());
          }
          if ( v2 != v )
            NCRYSTAL_THROW2(LogicError,"Normalisation of parameter \""<<fn
                            <<"\" is not idempotent (\""<<defval_raw.value()
                            <<"\" -> \""<<v<<"\" -> \""<<v2<<"\").");
          d.defaultValue = std::move(v);
        }
        return VarDefAccess::create( std::move(d) );
      }

      std::string rawDbl( double v )
      {
        return dbl2shortstr( v == 0.0 ? 0.0 : v ).to_string();
      }

      //Description of the allowed range given its limits, if any (e.g. "must
      //be at least 0", "must be in the range 1 .. 10Aa" or "must be greater
      //than 0 and at most 1"):
      std::string rangeDescr( const Optional<std::string>& lo,
                              const Optional<std::string>& hi,
                              Bounds b = Bounds::Closed )
      {
        const bool lo_open = ( b == Bounds::OpenMin || b == Bounds::Open );
        const bool hi_open = ( b == Bounds::OpenMax || b == Bounds::Open );
        if ( lo.has_value() && hi.has_value() && !lo_open && !hi_open )
          return "must be in the range " + lo.value() + " .. " + hi.value();
        std::string lostr, histr;
        if ( lo.has_value() )
          lostr = ( lo_open ? "greater than " : "at least " ) + lo.value();
        if ( hi.has_value() )
          histr = ( hi_open ? "less than " : "at most " ) + hi.value();
        if ( lostr.empty() && histr.empty() )
          return {};
        if ( lostr.empty() || histr.empty() )
          return "must be " + lostr + histr;
        return "must be " + lostr + " and " + histr;
      }

      //Same for floating point limits (infinite means no limit), with values
      //written with unit except for zero:
      std::string rangeDescr( double vmin, double vmax, const char * unit,
                              Bounds b )
      {
        auto f = [unit]( double v ) -> Optional<std::string>
        {
          if ( !std::isfinite( v ) )
            return NullOpt;
          if ( v == 0.0 )
            return std::string("0");
          return dbl2shortstr( v ).to_string() + unit;
        };
        return rangeDescr( f( vmin ), f( vmax ), b );
      }

      bool inRange( double v, double vmin, double vmax, Bounds b )
      {
        const bool lo_open = ( b == Bounds::OpenMin || b == Bounds::Open );
        const bool hi_open = ( b == Bounds::OpenMax || b == Bounds::Open );
        return ( lo_open ? v > vmin : v >= vmin )
          && ( hi_open ? v < vmax : v <= vmax );
      }

      //Parse value (TUnits is Cfg::units_length etc., as for the built-in
      //variables), and check that it is finite and in range (in the base
      //unit). Returns the value and its normalised string (same as for
      //built-in variables):
      template<class TUnits>
      std::pair<double,std::string> parseUnits( const std::string& fn,
                                                const std::string& s,
                                                double vmin, double vmax,
                                                Bounds b )
      {
        auto opt = TUnits::parse( StrView( s ).trimmed() );
        if ( !opt.has_value() || std::isnan( opt.value().first ) ) {
          auto hint = Cfg::infSpellingHint( s );
          throwInvalidValue( fn, s, hint ? hint : "" );
        }
        const double v = ( opt.value().first == 0.0
                           ? 0.0 : opt.value().first );
        if ( !std::isfinite( v ) )
          throwInvalidValue( fn, s, "must be finite" );
        const char * unit = ( TUnits::actual_unit ? TUnits::actual_unit : "" );
        if ( !inRange( v, vmin, vmax, b ) )
          throwInvalidValue( fn, s, rangeDescr( vmin, vmax, unit, b ) );
        return { v, Cfg::valDblStrRep( v, opt.value().second ).to_string() };
      }

      template<class TUnits>
      VarDef makeUnitsDef( const std::string& prefix, const std::string& name,
                           std::string&& descr, Optional<double> dflt,
                           double vmin, double vmax,
                           Bounds b = Bounds::Closed )
      {
        nc_assert_always( vmin <= vmax );
        auto norm = [vmin,vmax,b]( const std::string& fn,
                                   const std::string& s )
        {
          return parseUnits<TUnits>( fn, s, vmin, vmax, b ).second;
        };
        auto json = []( std::ostream& os, const std::string& s )
        {
          auto v = TUnits::parse( StrView( s ) );
          nc_assert_always( v.has_value() );
          streamJSON( os, v.value().first );
        };
        Optional<std::string> raw;
        if ( dflt.has_value() )
          raw = rawDbl( dflt.value() );//bare number is in the base unit
        std::ostringstream ud;
        TUnits::listAvailableUnits( ud );
        return createDef( prefix, name, std::move(descr),
                          "floating point number", norm, std::move(raw), json,
                          ud.str(),
                          ( TUnits::actual_unit ? TUnits::actual_unit : "" ) );
      }

      std::string trimmedStr( const std::string&, const std::string& s )
      {
        return StrView( s ).trimmed().to_string();
      }

      std::array<double,3> parseVector( const std::string& fn, StrView s )
      {
        auto a = Cfg::parseThreeDoubles( s );
        if ( !a.has_value() )
          throwInvalidValue( fn, s.to_string(),
                             "must be three numbers like \"1,0,2.5\"" );
        auto& res = a.value();
        for ( auto& e : res ) {
          e = Cfg::sanitiseDblValue( e, fn.c_str() );
          if ( !std::isfinite( e ) )
            throwInvalidValue( fn, s.to_string(), "must be finite" );
        }
        return res;
      }

      std::string fmtVector( const std::array<double,3>& v )
      {
        return rawDbl( v[0] ) + ',' + rawDbl( v[1] ) + ',' + rawDbl( v[2] );
      }

      VarDef makeBoolDef( const std::string& prefix, const std::string& name,
                          std::string&& descr, Optional<bool> dflt )
      {
        auto norm = []( const std::string& fn,
                        const std::string& s ) -> std::string
        {
          auto v = Cfg::parseBool( StrView( s ).trimmed() );
          if ( !v.has_value() )
            throwInvalidValue( fn, s,
                               "should be \"true\", \"1\", \"false\" or \"0\"" );
          return v.value() ? "1" : "0";
        };
        auto json = []( std::ostream& os, const std::string& s )
        {
          streamJSON( os, s == "1" );
        };
        Optional<std::string> raw;
        if ( dflt.has_value() )
          raw = std::string( dflt.value() ? "1" : "0" );
        return createDef( prefix, name, std::move(descr), "boolean", norm,
                          std::move(raw), json );
      }

      VarDef makeIntDef( const std::string& prefix, const std::string& name,
                         std::string&& descr, Optional<std::int64_t> dflt,
                         std::int64_t vmin, std::int64_t vmax )
      {
        nc_assert_always( vmin <= vmax );
        auto norm = [vmin,vmax]( const std::string& fn,
                                 const std::string& s ) -> std::string
        {
          auto opt = StrView( s ).trimmed().toInt();
          if ( !opt.has_value() )
            throwInvalidValue( fn, s );
          if ( opt.value() < vmin || opt.value() > vmax ) {
            using lim = std::numeric_limits<std::int64_t>;
            auto f = []( std::int64_t v, std::int64_t nolimit )
            {
              return ( v == nolimit
                       ? Optional<std::string>() : std::to_string( v ) );
            };
            throwInvalidValue( fn, s, rangeDescr( f( vmin, lim::lowest() ),
                                                  f( vmax, lim::max() ) ) );
          }
          return std::to_string( opt.value() );
        };
        auto json = []( std::ostream& os, const std::string& s )
        {
          auto v = StrView( s ).toInt();
          nc_assert_always( v.has_value() );
          streamJSON( os, v.value() );
        };
        Optional<std::string> raw;
        if ( dflt.has_value() )
          raw = std::to_string( dflt.value() );
        return createDef( prefix, name, std::move(descr), "integer", norm,
                          std::move(raw), json );
      }

      VarDef makeVectorDef( const std::string& prefix, const std::string& name,
                            std::string&& descr, Optional<ThreeVector> dflt )
      {
        auto fn = fullName( prefix, name );
        auto norm = []( const std::string& n, const std::string& s )
        {
          return fmtVector( parseVector( n, s ) );
        };
        auto json = [fn]( std::ostream& os, const std::string& s )
        {
          auto v = parseVector( fn, s );
          os << '[';
          streamJSON( os, v[0] );
          os << ',';
          streamJSON( os, v[1] );
          os << ',';
          streamJSON( os, v[2] );
          os << ']';
        };
        Optional<std::string> raw;
        if ( dflt.has_value() ) {
          auto& v = dflt.value();
          raw = fmtVector( { v[0], v[1], v[2] } );
        }
        return createDef( prefix, name, std::move(descr), "vector (3D)", norm,
                          std::move(raw), json );
      }

      VarDef makeChoiceDef( const std::string& prefix, const std::string& name,
                            std::string&& descr, const VectS& choices,
                            Optional<std::string> dflt )
      {
        auto fn = fullName( prefix, name );
        if ( choices.empty() )
          NCRYSTAL_THROW2(LogicError,"No choices provided for \""<<fn<<"\"");
        for ( auto& c : choices ) {
          auto sv = StrView( c );
          if ( sv.empty() || sv.trimmed() != sv
               || findForbiddenChar( sv, Cfg::forbidden_chars_value_strreps,
                                     ExtraForbidOpt::RequireSimpleASCII )
                    .has_value() )
            NCRYSTAL_THROW2(LogicError,"Invalid choice \""<<c<<"\" for \""
                            <<fn<<"\"");
        }
        auto choicelist = joinstr( choices, StrView::make(", ") );
        auto norm = [choices,choicelist]( const std::string& n,
                                          const std::string& s )
          -> std::string
        {
          StrView sv = StrView( s ).trimmed();
          for ( auto& c : choices )
            if ( sv == c )
              return c;
          throwInvalidValue( n, s, "must be one of: " + choicelist );
        };
        return createDef( prefix, name, std::move(descr),
                          "string (one of: " + choicelist + ")", norm,
                          std::move(dflt) );
      }

      VarDef makeCustomDef( const std::string& prefix, const std::string& name,
                            std::string&& descr, Optional<std::string> dflt,
                            VarCustom::NormaliseFct normfct )
      {
        if ( !normfct )
          NCRYSTAL_THROW2(LogicError,"No normalise function provided for \""
                          <<fullName( prefix, name )<<"\"");
        auto norm = [normfct]( const std::string&, const std::string& s )
        {
          return normfct( s );
        };
        return createDef( prefix, name, std::move(descr), "string", norm,
                          std::move(dflt) );
      }
    }
  }
}

namespace NCRYSTAL_NAMESPACE {
  namespace FactCfg {
    namespace {
      //Value of a normalised string (which TUnits::parse always accepts):
      template<class TUnits>
      double decodeUnits( StrView s )
      {
        auto p = TUnits::parse( s );
        nc_assert_always( p.has_value() );
        return p.value().first;
      }
    }
  }
}

NCFC::VarBase::VarBase( VarDef&& d )
  : m_def( std::move(d) )
{
}

const std::string& NCFC::VarBase::fullName() const noexcept
{
  return VarDefAccess::data( m_def )->fullname;
}

const NC::Optional<std::string>& NCFC::VarBase::defaultStr() const
{
  return VarDefAccess::data( m_def )->defaultValue;
}

std::string NCFC::VarBase::normaliseRaw( StrView raw ) const
{
  const auto& d = *VarDefAccess::data( m_def );
  return normaliseChecked( d.name, d, raw );
}

NC::Optional<NC::StrView>
NCFC::VarBase::getSVImpl( const Cfg::CfgData& data,
                          const char * requestTypeName ) const
{
  const auto& opt_varid = VarDefAccess::data( m_def )->varid;
  if ( !opt_varid.has_value() )
    NCRYSTAL_THROW2(LogicError,"Factory cfg-variable \""<<fullName()<<"\" is"
                    " not registered (missing in cfgVarDefs()?)");
  const auto gr = Cfg::varGroup( opt_varid.value() );
  const StrView rt( requestTypeName );
  const bool ok = ( gr == Cfg::VarGroupId::Info
                    ? rt == "InfoRequest"
                    : ( gr == Cfg::VarGroupId::Absorption
                        ? rt == "AbsorptionRequest"
                        : rt == "ScatterRequest" ) );
  if ( !ok )
    NCRYSTAL_THROW2(LogicError,"Factory cfg-variable \""<<fullName()
                    <<"\" can not be read from a "<<rt);
  return Cfg::CfgManip::getFactVarValue( data, opt_varid.value() );
}

NCFC::VarBool::VarBool( std::string prefix, std::string name,
                        std::string descr, Optional<bool> dflt )
  : VarTyped( makeBoolDef( prefix, name, std::move(descr), dflt ) )
{
}

bool NCFC::VarBool::decode( StrView s ) const
{
  return s == "1";
}

NCFC::VarInt::VarInt( std::string prefix, std::string name,
                      std::string descr, Optional<std::int64_t> dflt,
                      std::int64_t vmin, std::int64_t vmax )
  : VarTyped( makeIntDef( prefix, name, std::move(descr), dflt, vmin, vmax ) )
{
}

std::int64_t NCFC::VarInt::decode( StrView s ) const
{
  auto v = s.toInt();
  nc_assert_always( v.has_value() );
  return v.value();
}

NCFC::VarDbl::VarDbl( std::string prefix, std::string name,
                      std::string descr, Optional<double> dflt,
                      double vmin, double vmax, Bounds b )
  : VarTyped( makeUnitsDef<Cfg::units_purenumberonly>( prefix, name,
                                                       std::move(descr),
                                                       dflt, vmin, vmax, b ) )
{
}

double NCFC::VarDbl::decode( StrView s ) const
{
  return decodeUnits<Cfg::units_purenumberonly>( s );
}

NCFC::VarLength::VarLength( std::string prefix, std::string name,
                            std::string descr, Optional<double> dflt,
                            double vmin, double vmax, Bounds b )
  : VarTyped( makeUnitsDef<Cfg::units_length>( prefix, name, std::move(descr),
                                               dflt, vmin, vmax, b ) )
{
}

double NCFC::VarLength::decode( StrView s ) const
{
  return decodeUnits<Cfg::units_length>( s );
}

NCFC::VarAngle::VarAngle( std::string prefix, std::string name,
                          std::string descr, Optional<double> dflt,
                          double vmin, double vmax, Bounds b )
  : VarTyped( makeUnitsDef<Cfg::units_angle>( prefix, name, std::move(descr),
                                              dflt, vmin, vmax, b ) )
{
}

double NCFC::VarAngle::decode( StrView s ) const
{
  return decodeUnits<Cfg::units_angle>( s );
}

NCFC::VarTemp::VarTemp( std::string prefix, std::string name,
                        std::string descr, Optional<Temperature> dflt )
  : VarTyped( makeUnitsDef<Cfg::units_temperature>(
                prefix, name, std::move(descr),
                ( dflt.has_value()
                  ? Optional<double>( dflt.value().dbl() ) : NullOpt ),
                Temperature::allowed_range.first,
                Temperature::allowed_range.second ) )
{
}

NC::Temperature NCFC::VarTemp::decode( StrView s ) const
{
  return Temperature{ decodeUnits<Cfg::units_temperature>( s ) };
}

NCFC::VarPressure::VarPressure( std::string prefix, std::string name,
                                std::string descr,
                                Optional<Pressure> dflt )
  : VarTyped( makeUnitsDef<Cfg::units_pressure>(
                prefix, name, std::move(descr),
                ( dflt.has_value()
                  ? Optional<double>( dflt.value().dbl() ) : NullOpt ),
                0.0, 1e15, Bounds::Open ) )//as Pressure::validate()
{
}

NC::Pressure NCFC::VarPressure::decode( StrView s ) const
{
  return Pressure{ decodeUnits<Cfg::units_pressure>( s ) };
}

NCFC::VarEnergy::VarEnergy( std::string prefix, std::string name,
                            std::string descr, Optional<NeutronEnergy> dflt )
  : VarTyped( makeUnitsDef<Cfg::units_energy>(
                prefix, name, std::move(descr),
                ( dflt.has_value()
                  ? Optional<double>( dflt.value().dbl() ) : NullOpt ),
                0.0, kInfinity ) )
{
}

NC::NeutronEnergy NCFC::VarEnergy::decode( StrView s ) const
{
  return NeutronEnergy{ decodeUnits<Cfg::units_energy>( s ) };
}

NCFC::VarVector::VarVector( std::string prefix, std::string name,
                            std::string descr, Optional<ThreeVector> dflt )
  : VarTyped( makeVectorDef( prefix, name, std::move(descr), dflt ) )
{
}

NC::ThreeVector NCFC::VarVector::decode( StrView s ) const
{
  auto v = parseVector( fullName(), s );
  return ThreeVector{ v[0], v[1], v[2] };
}

NCFC::VarChoice::VarChoice( std::string prefix, std::string name,
                            std::string descr, VectS choices,
                            Optional<std::string> dflt )
  : VarTyped( makeChoiceDef( prefix, name, std::move(descr), choices,
                             std::move(dflt) ) )
{
}

std::string NCFC::VarChoice::decode( StrView s ) const
{
  return s.to_string();
}

NCFC::VarStr::VarStr( std::string prefix, std::string name,
                      std::string descr, Optional<std::string> dflt )
  : VarTyped( createDef( prefix, name, std::move(descr), "string",
                         trimmedStr, std::move(dflt) ) )
{
}

std::string NCFC::VarStr::decode( StrView s ) const
{
  return s.to_string();
}

NCFC::VarCustom::VarCustom( std::string prefix, std::string name,
                            std::string descr, Optional<std::string> dflt,
                            NormaliseFct normfct )
  : VarTyped( makeCustomDef( prefix, name, std::move(descr), std::move(dflt),
                             std::move(normfct) ) )
{
}

std::string NCFC::VarCustom::decode( StrView s ) const
{
  return s.to_string();
}
