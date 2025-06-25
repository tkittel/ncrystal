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
#include "NCrystal/internal/utils/NCFMA.hh"
#include "NCrystal/internal/utils/NCMath.hh"
#include "NCrystal/internal/utils/NCString.hh"

namespace NC = NCrystal;

namespace NCRYSTAL_NAMESPACE {
  namespace Cfg {
    namespace {
      //0: does not start with "inf" (any case, after any sign), 1: allowed
      //spelling ("inf", "+inf" or "-inf"), 2: other spelling:
      int infSpelling( StrView sv )
      {
        sv = sv.trimmed();
        if ( !sv.empty() && ( sv[0] == '+' || sv[0] == '-' ) )
          sv = sv.substr(1);
        auto lc = []( char c ) { return ( c >= 'A' && c <= 'Z' )
                                   ? static_cast<char>( c - 'A' + 'a' ) : c; };
        if ( sv.size() < 3 || lc(sv[0]) != 'i' || lc(sv[1]) != 'n'
             || lc(sv[2]) != 'f' )
          return 0;
        return sv == StrView::make("inf") ? 1 : 2;
      }
    }

    const char * infSpellingHint( StrView sv )
    {
      return ( infSpelling( sv ) == 2
               ? "write infinite values as inf, +inf or -inf, without a unit"
               : nullptr );
    }

    Optional<ParsedDblValue> unitSplit(StrView sv)
    {
      sv = sv.trimmed();
      if ( infSpelling( sv ) == 2 )
        return NullOpt;
      auto val = sv.toDbl();
      StrView sv_unit = StrView::make("");
      if ( !val.has_value() ) {
        //Go look for a unit, simply collecting all alpha chars (and
        //underscores) from the end, after any final digits (as in "gcm3"):
        auto n = sv.size();
        while ( n && sv[n-1] >= '0' && sv[n-1] <= '9' )
          --n;
        const auto n_alpha_end = n;
        while ( n && ( isAlpha(sv[n-1]) || sv[n-1]=='_' ) )
          --n;
        if ( n == n_alpha_end )
          return NullOpt;//no unit
        val = sv.substr(0,n).trimmed().toDbl();
        if ( !val.has_value() )
          return NullOpt;
        sv_unit = sv.substr(n);
      }
      //The number is kept in its canonical spelling (e.g. "40.0 arcsec" ->
      //"40arcsec"), if there is room:
      const auto numstr = dbl2shortstr( val.value() );
      const auto n = numstr.size() + sv_unit.size();
      if ( n >= ValDbl_ShortStrOrigRep::max_strlen )
        return ParsedDblValue{ val.value(), sv_unit, { NullOpt } };
      char buf[ValDbl_ShortStrOrigRep::max_strlen];
      std::memcpy( &buf[0], numstr.data(), numstr.size() );
      std::memcpy( &buf[numstr.size()], sv_unit.data_begin(), sv_unit.size() );
      return ParsedDblValue{ val.value(), sv_unit,
                             ValDbl_ShortStrOrigRep( &buf[0], n ) };
    }

    namespace {
      //Result v of a conversion from Fahrenheit, with the rounding error of
      //the conversion removed (e.g. -459.4F -> 0.15K). Only needed below 100K
      //(above, units_temperature::rounded removes it), and only applied if v
      //is that close to a number of 12 digits, so values of higher precision
      //are left alone:
      double cleanConversion( double v )
      {
        if ( !( ncabs( v ) < 100.0 ) )
          return v;
        const auto w = dbl2shortstr( v, "%.12g" ).to_view().toDbl();
        constexpr double eps = std::numeric_limits<double>::epsilon();
        return ( w.has_value() && ncabs( w.value() - v )
                 <= 2.0 * eps * ( ncabs(v) + 273.15 ) ) ? w.value() : v;
      }

      //Kelvin from Celsius c: the exact decimal sum c+273.15 (e.g. 0.01 for
      //-273.14), i.e. the sum rounded to the decimals of c (in its shortest
      //spelling, at least 2). Only if the result has at most 15 significant
      //digits, so that the rounding error of the sum is far below the last
      //decimal (else the plain sum):
      double celsiusToKelvin( double c )
      {
        const double v = c + 273.15;
        if ( !std::isfinite( v ) )
          return v;
        const auto s = dbl2shortstr( c );
        const auto sv = s.to_view();
        const auto ie = sv.find_first_of( "eE" );
        const auto mant = ( ie == sv.npos ? sv : sv.substr( 0, ie ) );
        const auto ip = mant.find( '.' );
        int ndec = ( ip == mant.npos ? 0
                     : static_cast<int>( mant.size() - ip - 1 ) );
        if ( ie != sv.npos ) {
          const auto ex = sv.substr( ie + 1 ).toInt();
          if ( !ex.has_value() )
            return v;
          ndec -= static_cast<int>( ex.value() );
        }
        ndec = ncmax( ndec, 2 );
        //Number of integer digits, from exact powers of ten (as log10 is not
        //correctly rounded on all platforms):
        const double av = ncabs( v );
        int nint = 0;
        for ( double p10 = 1.0; av >= p10 && nint <= 16; p10 *= 10.0 )
          ++nint;
        if ( nint + ndec > 15 )
          return v;
        //Exact powers of ten, so the division gives the double nearest to
        //the decimal value (no locale-dependent text formatting):
        double p = 1.0;
        for ( int i = 0; i < ndec; ++i )
          p *= 10.0;
        return std::round( v * p ) / p;
      }
    }
  }
}

double NC::Cfg::units_temperature::rounded( double kelvin )
{
  if ( !std::isfinite( kelvin ) )
    return kelvin;
  return dbl2shortstr( kelvin, "%.15g" ).to_view().toDbl().value_or( kelvin );
}

NC::ShortStrDbl NC::Cfg::valDblStrRep( double value,
                                       const ValDbl_ShortStrOrigRep& unitrep )
{
  auto valstr = dbl2shortstr( value );
  if ( unitrep.empty() || valstr.size() <= unitrep.size() )
    return valstr;
  return ShortStrDbl( unitrep.to_view() );
}

NC::Cfg::ShortStrDblWithUnit
NC::Cfg::detail::valDblStrRepImpl( double value_in_unit,
                                   const char * unit,
                                   bool show_unit,
                                   const char * base_unit,
                                   const ValDbl_ShortStrOrigRep& origrep )
{
  auto append = []( StrView num, StrView u )
  {
    char buf[ShortStrDblWithUnit::max_strlen];
    nc_assert_always( num.size() + u.size() <= ShortStrDblWithUnit::max_strlen );
    std::memcpy( &buf[0], num.data_begin(), num.size() );
    if ( u.size() )
      std::memcpy( &buf[num.size()], u.data_begin(), u.size() );
    return ShortStrDblWithUnit( &buf[0], num.size() + u.size() );
  };
  const auto numstr = dbl2shortstr( value_in_unit );
  const auto res = append( numstr.to_view(),
                           show_unit ? StrView(unit) : StrView::make("") );
  if ( origrep.empty() )
    return res;
  //The input number in its own unit. Without a unit, it is in the base unit,
  //which must then be shown when show_unit is set:
  auto orig = origrep.to_view();
  const char last = orig[orig.size()-1];
  const bool orig_has_unit = !( ( last >= '0' && last <= '9' ) || last == '.' );
  const auto origres = ( show_unit && !orig_has_unit
                         ? append( orig, StrView(base_unit) )
                         : append( orig, StrView::make("") ) );
  return origres.size() < res.size() ? origres : res;
}

NC::Optional<std::pair<double,NC::Cfg::ValDbl_ShortStrOrigRep>>
NC::Cfg::units_temperature::parse(StrView sv)
{
  auto opt_p = unitSplit(sv);
  if (!opt_p.has_value())
    return NullOpt;
  auto& p = opt_p.value();
  if ( p.unit == StrView::make("C") )
    p.value = celsiusToKelvin( p.value );
  else if ( p.unit == StrView::make("F") )
    p.value = cleanConversion( ncfma( 1/1.8, p.value, 273.15-(32/1.8) ) );
  else if ( !p.unit.empty() && p.unit != StrView::make("K") )
    return NullOpt;
  //Always encoded as the number in kelvin:
  return std::make_pair( rounded( p.value ),
                         ValDbl_ShortStrOrigRep( NullOpt ) );
}

void NC::Cfg::units_temperature::listAvailableUnits(std::ostream& os)
{
  os << "K [default], C, F";
}

void NC::Cfg::units_length::listAvailableUnitsNoDefault(std::ostream& os )
{
  os << "Aa, nm, mu, mm, cm, m";
}
void NC::Cfg::units_length::listAvailableUnits(std::ostream& os )
{
  os << "Aa [default], nm, mu, mm, cm, m";
}

void NC::Cfg::units_angle::listAvailableUnits(std::ostream& os)
{
  os << units_descr;
}

NC::Optional<std::pair<double,NC::Cfg::ValDbl_ShortStrOrigRep>>
NC::Cfg::units_length::parse(StrView sv)
{
  auto opt_p = unitSplit(sv);
  if (!opt_p.has_value())
    return NullOpt;
  auto& p = opt_p.value();
  constexpr auto uAa = StrView::make("Aa");
  if ( p.unit.empty() || p.unit == uAa ) {
    //already in final unit, peel off any trailing "Aa" on p.origStrRep.
    auto osv = p.origStrRep.to_view().trimmed();
    if ( osv.endswith(uAa) )
      p.origStrRep = ValDbl_ShortStrOrigRep( osv.substr(0,osv.size()-uAa.size()) );
  } else if ( p.unit == StrView::make("nm") ) {
    p.value *= 10.0;
  } else if ( p.unit == StrView::make("mu") ) {
    p.value *= 1e4;
  } else if ( p.unit == StrView::make("mm") ) {
    p.value *= 1e7;
  } else if ( p.unit == StrView::make("cm") ) {
    p.value *= 1e8;
  } else if ( p.unit == StrView::make("m") ) {
    p.value *= 1e10;
  } else {
    return NullOpt;
  }
  return std::make_pair(p.value,p.origStrRep);
}

NC::Optional<std::pair<double,NC::Cfg::ValDbl_ShortStrOrigRep>>
NC::Cfg::units_purenumberonly::parse(StrView sv)
{
  auto opt_p = unitSplit(sv);
  if ( !opt_p.has_value())
    return NullOpt;
  auto& p = opt_p.value();
  if ( !p.unit.empty() )
    return NullOpt;
  return std::make_pair(p.value,p.origStrRep);
}

NC::Optional<std::pair<double,NC::Cfg::ValDbl_ShortStrOrigRep>>
NC::Cfg::units_angle::parse(StrView sv)
{
  auto opt_p = unitSplit(sv);
  if (!opt_p.has_value())
    return NullOpt;
  auto& p = opt_p.value();
  constexpr auto uRad = StrView::make("rad");
  if ( p.unit.empty() || p.unit == uRad ) {
    //already in final unit, peel off any trailing "rad" on p.origStrRep.
    auto osv = p.origStrRep.to_view().trimmed();
    if ( osv.endswith(uRad) )
      p.origStrRep = ValDbl_ShortStrOrigRep( osv.substr(0,osv.size()-uRad.size()) );
  } else if ( p.unit == StrView::make("deg") ) {
    p.value *= kDeg;
  } else if ( p.unit == StrView::make("arcmin") ) {
    p.value *= kArcMin;
  } else if ( p.unit == StrView::make("arcsec") ) {
    p.value *= kArcSec;
  } else {
    return NullOpt;
  }
  return std::make_pair(p.value,p.origStrRep);
}

NC::Optional<std::pair<double,NC::Cfg::ValDbl_ShortStrOrigRep>>
NC::Cfg::units_energy::parse(StrView sv)
{
  auto opt_p = unitSplit(sv);
  if (!opt_p.has_value())
    return NullOpt;
  auto& p = opt_p.value();
  constexpr auto ueV = StrView::make("eV");
  if ( p.unit.empty() || p.unit == ueV ) {
    //already in final unit, peel off any trailing "eV" on p.origStrRep.
    auto osv = p.origStrRep.to_view().trimmed();
    if ( osv.endswith(ueV) )
      p.origStrRep = ValDbl_ShortStrOrigRep( osv.substr(0,osv.size()-ueV.size()) );
  } else if ( p.unit == StrView::make("neV") ) {
    p.value /= 1e9;
  } else if ( p.unit == StrView::make("meV") ) {
    p.value /= 1e3;
  } else if ( p.unit == StrView::make("keV") ) {
    p.value *= 1e3;
  } else if ( p.unit == StrView::make("MeV") ) {
    p.value *= 1e6;
  } else if ( p.unit == StrView::make("GeV") ) {
    p.value *= 1e9;
  } else {
    return NullOpt;
  }
  return std::make_pair(p.value,p.origStrRep);
}

NC::Optional<std::pair<double,NC::Cfg::ValDbl_ShortStrOrigRep>>
NC::Cfg::units_pressure::parse(StrView sv)
{
  auto opt_p = unitSplit(sv);
  if (!opt_p.has_value())
    return NullOpt;
  auto& p = opt_p.value();
  constexpr auto uPa = StrView::make("Pa");
  if ( p.unit.empty() || p.unit == uPa ) {
    //already in final unit, peel off any trailing "Pa" on p.origStrRep.
    auto osv = p.origStrRep.to_view().trimmed();
    if ( osv.endswith(uPa) )
      p.origStrRep = ValDbl_ShortStrOrigRep( osv.substr(0,osv.size()-uPa.size()) );
  } else if ( p.unit == StrView::make("hPa") || p.unit == StrView::make("mbar") ) {
    p.value *= 100.0;
  } else if ( p.unit == StrView::make("kPa") ) {
    p.value *= 1000.0;
  } else if ( p.unit == StrView::make("bar") ) {
    p.value *= 1e5;
  } else if ( p.unit == StrView::make("atm") ) {
    p.value *= Pressure::one_atm_raw();
  } else {
    return NullOpt;
  }
  return std::make_pair(p.value,p.origStrRep);
}

void NC::Cfg::units_pressure::listAvailableUnits(std::ostream& os)
{
  os << "Pa [default], hPa, mbar, kPa, bar, atm";
}

NC::Optional<std::pair<double,NC::Cfg::ValDbl_ShortStrOrigRep>>
NC::Cfg::units_density::parse(StrView sv)
{
  auto opt_p = unitSplit(sv);
  if (!opt_p.has_value())
    return NullOpt;
  auto& p = opt_p.value();
  constexpr auto ugcm3 = StrView::make("gcm3");
  if ( p.unit.empty() || p.unit == ugcm3 ) {
    //already in final unit, peel off any trailing "gcm3" on p.origStrRep.
    auto osv = p.origStrRep.to_view().trimmed();
    if ( osv.endswith(ugcm3) )
      p.origStrRep = ValDbl_ShortStrOrigRep( osv.substr(0,osv.size()-ugcm3.size()) );
  } else if ( p.unit == StrView::make("kgm3") ) {
    p.value /= 1000.0;
  } else {
    return NullOpt;
  }
  return std::make_pair(p.value,p.origStrRep);
}

void NC::Cfg::units_density::listAvailableUnits(std::ostream& os)
{
  os << "gcm3 [default], kgm3";
}

void NC::Cfg::units_energy::listAvailableUnits(std::ostream& os)
{
  os << "eV [default], neV, meV, keV, MeV, GeV";
}

NC::Optional<bool> NC::Cfg::parseBool( StrView sv )
{
  if ( sv == StrView::make("true") || sv == StrView::make("1") )
    return true;
  if ( sv == StrView::make("false") || sv == StrView::make("0") )
    return false;
  return NullOpt;
}

NC::Optional<std::array<double,3>> NC::Cfg::parseThreeDoubles( StrView sv )
{
  std::array<double,3> res;
  for ( auto idx : ncrange(3) ) {
    auto i = sv.find(',');
    if ( ( i == StrView::npos ) != ( idx == 2 ) )
      return NullOpt;
    auto v = sv.substr(0,i).trimmed().toDbl();
    if ( !v.has_value() )
      return NullOpt;
    res[idx] = v.value();
    sv = sv.substr( i < StrView::npos ? i+1 : StrView::npos );//skip comma
  }
  return res;
}

double NC::Cfg::checkFiniteDbl( double v, const char * parname )
{
  v = sanitiseDblValue( v, parname );
  if ( !std::isfinite( v ) )
    NCRYSTAL_THROW2(BadInput,"Infinite value provided for parameter \""
                    <<parname<<"\"");
  return v;
}

NC::Vector NC::Cfg::checkVector( const Vector& v, const char * parname )
{
  Vector res( checkFiniteDbl( v[0], parname ),
              checkFiniteDbl( v[1], parname ),
              checkFiniteDbl( v[2], parname ) );
  const double amax = ncmax( ncabs( res[0] ),
                             ncmax( ncabs( res[1] ), ncabs( res[2] ) ) );
  if ( !( amax > 0.0 ) )
    NCRYSTAL_THROW2(BadInput,"Null vector provided for parameter \""
                    <<parname<<"\"");
  //Only directions matter, so extreme scales (whose squares could overflow or
  //underflow in later calculations) are brought near 1 by an exact power of
  //two:
  if ( !( amax >= 1e-100 && amax <= 1e100 ) ) {
    const int e = -std::ilogb( amax );
    for ( auto i : ncrange(3) )
      res[i] = std::ldexp( res[i], e );
  }
  return res;
}

void NC::Cfg::throwSyntaxError( const char * parname, StrView value )
{
  NCRYSTAL_THROW2(BadInput,"Syntax error - invalid value \""<<value
                  <<"\" provided for parameter \""<<parname<<"\"");
}

NC::Optional<std::pair<NC::Vector,std::string>>
NC::Cfg::parseVector( StrView sv, const char * parname )
{
  auto xyz = parseThreeDoubles( sv );
  if ( !xyz.has_value() )
    return NullOpt;
  const auto& a = xyz.value();
  const auto v = checkVector( Vector( a[0], a[1], a[2] ), parname );
  return std::make_pair( v, vectorStr( v ) );
}

std::string NC::Cfg::vectorStr( const Vector& v )
{
  std::string text;
  for ( auto i : ncrange(3) ) {
    if ( i )
      text += ',';
    text += dbl2shortstr( v[i] ).to_view().to_string();
  }
  return text;
}

const char * NC::Cfg::crysBasisName( OrientDir::CrysDir::Basis b )
{
  using Basis = OrientDir::CrysDir::Basis;
  return ( b == Basis::Cartesian ? "crys"
           : ( b == Basis::HKL ? "crys_hkl" : "crys_uvw" ) );
}

const char * NC::Cfg::crysBasisJSONName( OrientDir::CrysDir::Basis b )
{
  using Basis = OrientDir::CrysDir::Basis;
  return ( b == Basis::Cartesian ? "cartesian"
           : ( b == Basis::HKL ? "hkl" : "uvw" ) );
}

NC::Optional<NC::OrientDir::CrysDir::Basis>
NC::Cfg::crysBasisFromName( StrView name )
{
  using Basis = OrientDir::CrysDir::Basis;
  for ( auto b : { Basis::Cartesian, Basis::HKL, Basis::UVW } )
    if ( name == StrView( crysBasisName( b ) ) )
      return b;
  return NullOpt;
}

void NC::Cfg::standardInputStrSanityCheck( const char * parname, StrView strrep )
{
  if ( !strrep.has_value() )
    NCRYSTAL_THROW2(BadInput,"Error - StrView without value provided"
                    " for parameter \""<<parname<<"\"");
  auto badchar_strrep = findForbiddenChar( strrep,
                                           forbidden_chars_value_strreps,
                                           ExtraForbidOpt::RequireSimpleASCII );
  if ( badchar_strrep.has_value() )
    NCRYSTAL_THROW2(BadInput,"Forbidden character "<<badchar_strrep.value()
                    <<" in "<<parname<<" parameter value!");
}


namespace NCRYSTAL_NAMESPACE {
  namespace Cfg {
    namespace {

      uint32_t consumeUI32( const char*& buf )
      {
        uint32_t v;
        std::memcpy( &v, buf, sizeof(v) );
        buf += sizeof(uint32_t);
        return v;

      }

      StrView consumeSV( const char*& buf )
      {
        uint32_t len = consumeUI32(buf);
        StrView v{ buf, (std::size_t)len  };
        buf += len;
        return v;
      }

      using CKVM_Buf = std::vector<char>;//fixme SmallVector<char,512> gives
                                         //compilation errors (and not just the
                                         //obvious .reserve thing)...
      void streamBuf( CKVM_Buf& buf, const char * it, std::size_t n )
      {
        for ( std::size_t i = 0; i < n; ++i ) {
          char val = *it++;
          buf.push_back( val );
        }
      }

      void streamUI32( CKVM_Buf& buf, uint32_t v )
      {
        const char * b = reinterpret_cast<const char*>(&v);
        streamBuf( buf, b, sizeof(uint32_t) );
      }

      void streamSV( CKVM_Buf& buf, const StrView& sv )
      {
        auto n = sv.size();
        nc_assert_always( n < 1000000000 );
        streamUI32( buf, (uint32_t)n );
        streamBuf( buf, sv.data_begin(), n );
      }

    }

    //NOTICE: Constructors are carefully written to ensure that the StrView's in
    //m_dec refer to data in m_enc, and also that m_dec is sorted!
    CfgKeyValMap::CfgKeyValMap( const EncodedData& d )
      : m_enc(d)
    {
      m_dec = decode( m_enc );//decoding must refer to the object on m_enc, not
                              //the original "d", since there might have been a
                              //copy of the data storage area (if VarBuf does
                              //not use remote storage).
    }

    CfgKeyValMap::CfgKeyValMap( const DecodedData& d, VarId v )
      : CfgKeyValMap( encode( d, v ) )
    {
    }

    CfgKeyValMap::DecodedData CfgKeyValMap::decode( const EncodedData& data )
    {
      DecodedData res;
      const char * buf = data.data();
      uint32_t ndata = consumeUI32(buf);
      for ( uint32_t idata = 0; idata < ndata; ++idata ) {
        auto key = consumeSV(buf);
        auto val = consumeSV(buf);
        res.emplace_back( key, val );
      }
      nc_assert_always( std::is_sorted( res.begin(), res.end() ) );//fixme _always
      return res;
    }

    CfgKeyValMap::EncodedData CfgKeyValMap::encode( const DecodedData& raw,
                                                    VarId varId )
    {
      DecodedData data = raw;
      std::stable_sort( data.begin(), data.end() );
      CKVM_Buf buf;
      buf.reserve(512);
      nc_assert_always( data.size() < 1000000000 );
      streamUI32( buf, (uint32_t)data.size() );
      for ( auto i : ncrange( data.size() ) ) {
        const auto& sv_key = data.at(i).first;
        //sanity check key and ensure uniqueness:
        if ( sv_key.empty()
             ||!sv_key.contains_only("abcdefghijklmnopqrstuvwxyz_0123456789"))
          NCRYSTAL_THROW2(BadInput, "CfgKeyValMap::encode invalid key \""
                          <<sv_key<<"\"");
        for ( auto j : ncrange(i) ) {
          if ( sv_key == data.at(j).first )
            NCRYSTAL_THROW2(BadInput, "CfgKeyValMap::encode duplicate key \""
                            <<data.at(i).first<<"\"");
        }
        //sanity check value:
        const auto& sv_val = data.at(i).second;
        if (!sv_val.isSimpleASCII( StrView::AllowTabs::No,
                                   StrView::AllowNewLine::No ))
          NCRYSTAL_THROW2(BadInput, "CfgKeyValMap::encode invalid chars in"
                          " value for key \""<<data.at(i).first<<"\"");
        //stream key and value:
        streamSV( buf, sv_key );
        streamSV( buf, sv_val );
      }
      return VarBuf( buf.data(), buf.size(), varId );
    }

    void CfgKeyValMap::stream( std::ostream& os ) const
    {
      os << "CfgKeyValMap( varid="
         << static_cast<std::underlying_type<VarId>::type>(varId());
      for ( auto& e : m_dec )
        os<<", \""<<e.first<<"\": \""<<e.second<<"\"";
      os << ")";
    }

    void CfgKeyValMap::streamJSON( std::ostream& os ) const
    {
      os << '{';
      bool first(true);
      for ( auto& e : m_dec ) {
        if ( first )
          first = false;
        else
          os << ',';
        ::NCrystal::streamJSON(os,e.first);
        os << ':';
        ::NCrystal::streamJSON(os,e.second);
      }
      os << '}';
    }

    StrView CfgKeyValMap::getValue( StrView key ) const
    {
      //datasets are normally tiny => just do a linear search.
      for ( auto& e : m_dec )
        if ( e.first == key )
          return e.second;
      NCRYSTAL_THROW2(BadInput,
                      "CfgKeyValMap::getValue invalid key \""<<key<<"\"");
    }

    StrView CfgKeyValMap::getValue( StrView key, StrView defval ) const
    {
      //datasets are normally tiny => just do a linear search.
      for ( auto& e : m_dec )
        if ( e.first == key )
          return e.second;
      return defval;
    }

    bool CfgKeyValMap::hasValue( StrView key ) const
    {
      //datasets are normally tiny => just do a linear search.
      for ( auto& e : m_dec )
        if ( e.first == key )
          return true;
      return false;
    }

  }
}
