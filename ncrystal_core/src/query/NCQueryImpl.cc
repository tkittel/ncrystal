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

#include "NCQueryImpl.hh"
#include "NCrystal/internal/utils/NCString.hh"
#include "NCrystal/internal/cfgutils/NCCfgTypes.hh"

namespace NC = NCrystal;

void NC::QueryImpl::validateQuery( const Query& query )
{
  if ( query.empty() )
    NCRYSTAL_THROW2(BadInput,
                    "Invalid JSON query (query is empty)");

  //An argument following one with the exact content "RAWDATA" is exempted
  //from the checks below (e.g. for raw NCMAT data), and so are all arguments
  //following one with the exact content "RAWMODE" (e.g. for raw user input):
  constexpr auto sv_rawdata = StrView::make("RAWDATA");
  constexpr auto sv_rawmode = StrView::make("RAWMODE");
  bool rawdata = false;
  for ( auto& e : query ) {
    if ( rawdata ) {
      rawdata = false;
      continue;
    }
    if ( e == sv_rawmode )
      break;
    rawdata = ( e == sv_rawdata );
    //Enforce lack of leading '-' in query strings to make it easier to accept
    //query strings from the command line, and in general not allowing more
    //chars than absolutely necessary to accept NCrystal cfg-strings.
    auto badchar
      = findForbiddenChar( e, Cfg::forbidden_chars_multiphase );
    if ( badchar.has_value() )
      NCRYSTAL_THROW2(BadInput,"Forbidden character "<<badchar.value()
                      <<" in query! Problem found in: \""<<e<<'"');
    if ( e.ltrimmed().startswith('-') )
      NCRYSTAL_THROW2(BadInput,"Query items can not start with a \"-\""
                      " character. Problem found in: \"" << e << '"' );
  }
}

NC::VectD NC::QueryImpl::decodeHexDoubles( StrView s )
{
  static_assert( std::numeric_limits<double>::is_iec559
                 && sizeof(double) == sizeof(std::uint64_t), "" );
  if ( s.size() % 16 != 0 )
    NCRYSTAL_THROW2(BadInput,"Invalid hex encoded doubles (length "
                    << s.size() << " is not a multiple of 16)");
  auto hexval = [&s]( char c ) -> std::uint64_t
  {
    if ( c >= '0' && c <= '9' )
      return static_cast<std::uint64_t>( c - '0' );
    if ( c >= 'a' && c <= 'f' )
      return static_cast<std::uint64_t>( c - 'a' + 10 );
    if ( c >= 'A' && c <= 'F' )
      return static_cast<std::uint64_t>( c - 'A' + 10 );
    NCRYSTAL_THROW2(BadInput,"Invalid character in hex encoded doubles: \""
                    << s << '"');
  };
  VectD res;
  res.reserve( s.size() / 16 );
  const char * c = s.data_begin();
  while ( c != s.data_begin() + s.size() ) {
    //Byte k (two hex digits) holds bits 8k..8k+7:
    std::uint64_t u = 0;
    for ( unsigned k = 0; k < 8; ++k, c += 2 )
      u |= ( ( hexval( c[0] ) << 4 ) | hexval( c[1] ) ) << ( 8 * k );
    double d;
    std::memcpy( &d, &u, sizeof(d) );
    res.push_back( d );
  }
  return res;
}

void NC::QueryImpl::streamKernelJSON( std::ostream& os, const SABData& sab,
                                      bool withSuggestedEmax,
                                      Optional<Temperature> teff,
                                      const VectD* egrid )
{
  os << "{\"alpha\":";
  streamJSON( os, sab.alphaGrid() );
  os << ",\"beta\":";
  streamJSON( os, sab.betaGrid() );
  os << ",\"sab\":";
  streamJSON( os, sab.sab() );
  os << ",\"suggested_emax\":";
  if ( withSuggestedEmax )
    streamJSON( os, sab.suggestedEmax() );
  else
    os << "null";
  os << ",\"teff\":";
  if ( teff.has_value() )
    streamJSON( os, teff.value().dbl() );
  else
    os << "null";
  if ( egrid ) {
    os << ",\"egrid\":";
    streamJSON( os, *egrid );
  }
  os << '}';
}
