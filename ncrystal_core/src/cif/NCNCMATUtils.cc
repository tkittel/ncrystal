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

#include "NCrystal/internal/cif/NCNCMATUtils.hh"
#include "NCrystal/internal/utils/NCAtomUtils.hh"
#include "NCrystal/internal/utils/NCNumFmt.hh"
#include "NCrystal/internal/utils/NCMath.hh"
#include "NCrystal/internal/utils/NCString.hh"

namespace NC = NCrystal;
namespace NCU = NCrystal::NCMATUtils;

namespace NCRYSTAL_NAMESPACE {
  namespace {

    //Set res to a*b or a+b, returning false on overflow:
    bool mulOK( std::uint64_t a, std::uint64_t b, std::uint64_t& res )
    {
      if ( a && b > std::numeric_limits<std::uint64_t>::max() / a )
        return false;
      res = a * b;
      return true;
    }
    bool addOK( std::uint64_t a, std::uint64_t b, std::uint64_t& res )
    {
      if ( b > std::numeric_limits<std::uint64_t>::max() - a )
        return false;
      res = a + b;
      return true;
    }

    //Numerator and denominator of a text "p/q":
    bool parseFraction( const std::string& t,
                        std::uint64_t& p, std::uint64_t& q )
    {
      const auto i = t.find('/');
      if ( i == t.npos )
        return false;
      const StrView sv( t );
      return ( safe_str2uint( sv.substr( 0, i ), p )
               && safe_str2uint( sv.substr( i + 1 ), q ) && p && q );
    }

    //Exact fractions count*occupancy/sum (cf. elementFractions) if all
    //occupancy texts are fractions p/q (or empty for 1), no 64 bit integer
    //overflows, and all denominators are at most 1000 (for readability),
    //otherwise false:
    bool exactElementFractions( Span<const std::uint64_t> counts,
                                SmallVector<NCU::ElementFraction,6>& res )
    {
      constexpr std::size_t n6 = 6;
      SmallVector<std::uint64_t,n6> pp, qq;
      std::uint64_t lcm = 1;
      for ( auto& e : res ) {
        std::uint64_t p = 1, q = 1;
        if ( !e.occupancyText.empty()
             && !parseFraction( e.occupancyText, p, q ) )
          return false;
        pp.push_back( p );
        qq.push_back( q );
        if ( !mulOK( lcm / ncconstexpr_gcd( lcm, q ), q, lcm ) )
          return false;
      }
      SmallVector<std::uint64_t,n6> w;
      std::uint64_t wsum = 0;
      for ( auto i : ncrange( res.size() ) ) {
        std::uint64_t v;
        if ( !mulOK( pp[i], lcm / qq[i], v ) || !mulOK( counts[i], v, v )
             || !addOK( wsum, v, wsum ) )
          return false;
        w.push_back( v );
      }
      for ( auto& v : w )
        if ( wsum / ncconstexpr_gcd( v, wsum ) > 1000 )
          return false;
      for ( auto i : ncrange( res.size() ) ) {
        const auto g = ncconstexpr_gcd( w[i], wsum );
        const auto p = w[i] / g;
        const auto q = wsum / g;
        auto& e = res[i];
        e.fraction = static_cast<double>( p ) / static_cast<double>( q );
        e.fractionText = ( p == q ? std::string("1")
                           : std::to_string( p ) + '/' + std::to_string( q ) );
      }
      return true;
    }

    //Value of an occupancy text (empty for 1):
    double occupancyValue( const std::string& t )
    {
      if ( t.empty() )
        return 1.0;
      std::uint64_t p, q;
      if ( parseFraction( t, p, q ) )
        return static_cast<double>( p ) / static_cast<double>( q );
      return str2dbl( t );
    }
  }
}

NCU::ParsedAtomComposition NCU::parseAtomComposition( StrView text )
{
  auto badInput = []( const std::string& reason )
  {
    NCRYSTAL_THROW2(BadInput,"Invalid composition syntax"<<reason);
  };
  ParsedAtomComposition res;
  auto words = text.split();
  Span<const StrView> parts( words );
  if ( words.size() > 2 && words.at(1) == "is" ) {
    res.name = words.front().to_string();
    parts = Span<const StrView>( words.begin() + 2, words.end() );
  }
  if ( parts.empty() )
    badInput("");
  AtomUtils::AtomComposition c;
  if ( parts.size() == 1 ) {
    c.names.push_back( parts.front().to_string() );
    c.fractions.push_back( 1.0 );
  } else {
    if ( parts.size() % 2 != 0 )
      badInput("");
    for ( std::size_t i = 0; i < parts.size(); i += 2 ) {
      auto fr = parts[i].toDbl();
      if ( !fr.has_value() )
        badInput(": invalid fraction specification \""
                 + parts[i].to_string() + "\"");
      c.names.push_back( parts[i+1].to_string() );
      c.fractions.push_back( fr.value() );
    }
  }
  res.composition = AtomUtils::normaliseAtomComposition( c );
  return res;
}

NCU::LabelAssignment
NCU::assignLabels( Span<const AtomUtils::AtomComposition> roles, double rtol )
{
  auto singleName
    = []( const AtomUtils::AtomComposition& c ) -> const std::string*
  {
    nc_assert( !c.names.empty() && c.names.size() == c.fractions.size() );
    return c.names.size() == 1 ? &c.names.front() : nullptr;
  };
  LabelAssignment res;
  unsigned xidx = 0;
  for ( auto& c : roles ) {
    const std::string* single = singleName( c );
    if ( single ) {
      unsigned nsame = 0;
      for ( auto& o : roles ) {
        const std::string* os = singleName( o );
        if ( os && *os == *single )
          ++nsame;
      }
      if ( nsame == 1 ) {
        res.labels.push_back( *single );
        continue;
      }
    }
    if ( ++xidx > 10000 )
      NCRYSTAL_THROW(BadInput,"Material requires more than 10000 special"
                     " labels which is not supported by NCMAT (allowed are"
                     " only X1,X2,...,X9999 and X)");
    std::string lbl = ( xidx == 10000 ? std::string("X")
                        : "X" + std::to_string( xidx ) );
    std::string line = lbl + " is";
    if ( single ) {
      nc_assert( c.fractions.front() == 1.0 );
      line += ' ';
      line += *single;
    } else {
      //(no fractions p/q, which the @ATOMDB section does not allow):
      const auto ftxt = fmtRelTolVector( c.fractions, rtol, false, false );
      for ( auto i : ncrange( ftxt.size() ) ) {
        line += ' ';
        line += ftxt[i];
        line += ' ';
        line += c.names[i];
      }
    }
    res.labels.push_back( std::move( lbl ) );
    res.atomdbLines.push_back( std::move( line ) );
  }
  return res;
}

NC::SmallVector<NCU::ElementFraction,6>
NCU::elementFractions( Span<const std::uint64_t> counts,
                       Span<const double> occupancies,
                       double rtol )
{
  nc_assert_always( counts.size() == occupancies.size() );
  SmallVector<ElementFraction,6> res;
  for ( auto occu : occupancies ) {
    if ( !( occu > 0.0 && occu <= 1.0 ) )
      NCRYSTAL_THROW2(BadInput,"Invalid site occupancy: "<<occu);
    ElementFraction e;
    if ( occu != 1.0 )
      e.occupancyText = fmtRelTol( occu, rtol, true, 40 );
    e.fraction = 0.0;
    res.push_back( std::move( e ) );
  }
  for ( auto c : counts )
    if ( !c )
      NCRYSTAL_THROW(BadInput,"Atom counts must be positive");
  if ( res.empty() || exactElementFractions( counts, res ) )
    return res;

  //Fractions from the occupancies as written, and formatted as numbers:
  SmallVector<double,6> w;
  StableSum wsum;
  for ( auto i : ncrange( res.size() ) ) {
    w.push_back( static_cast<double>( counts[i] )
                 * occupancyValue( res[i].occupancyText ) );
    wsum.add( w.back() );
  }
  const double s = wsum.sum();
  for ( auto& v : w )
    v /= s;
  const auto texts = fmtRelTolVector( w, rtol, false, true, 40 );
  for ( auto i : ncrange( res.size() ) ) {
    res[i].fraction = w[i];
    res[i].fractionText = texts[i];
  }
  return res;
}
