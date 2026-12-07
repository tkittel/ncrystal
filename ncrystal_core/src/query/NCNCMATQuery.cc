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

#include "NCNCMATQuery.hh"
#include "NCQueryImpl.hh"
#include "NCrystal/internal/cif/NCNCMATUtils.hh"
#include "NCrystal/internal/utils/NCString.hh"
#include "NCrystal/internal/utils/NCMath.hh"

namespace NC = NCrystal;

void NC::NCMATQuery::JSONQuery( std::ostream& os, const Query& query )
{
  auto invalid = [&query](const char * reason){
    std::ostringstream ss;
    ss << "Invalid ncmat query: ";
    streamJSON( ss, query );//trick: use streamJSON for easy format.
    if ( reason )
      ss<< " ("<<reason<<')';
    NCRYSTAL_THROW( BadInput, ss.str() );
  };
  constexpr auto sv_ncmat = StrView::make("ncmat");
  if ( query.size() < 2 || query.front() != sv_ncmat ) {
    invalid(nullptr);
    return;
  }
  //shift off the "ncmat" and key entries:
  const auto& key = query.at(1).trimmed();
  auto arg = [&query]( std::size_t i ) { return query.at(i+2); };
  const std::size_t nargs = static_cast<std::size_t>(query.size()-2);
  //Whether the argument at position i is "RAWDATA" (followed by the raw
  //argument, cf. QueryImpl::validateQuery):
  constexpr auto sv_rawdata = StrView::make("RAWDATA");
  auto isRaw = [&arg,nargs,sv_rawdata]( std::size_t i ) {
    return i + 1 < nargs && arg(i) == sv_rawdata;
  };
  //Relative tolerance of the number formatting:
  auto rtolArg = [&arg,&invalid]( std::size_t i ) {
    auto r = arg(i).toDbl();
    //(NaN check first, since ordered comparisons with NaN can raise
    //FE_INVALID):
    if ( !r.has_value() || ncisnan( r.value() )
         || !( r.value() >= 0.0 && r.value() <= 1e-3 ) )
      invalid("RTOL must be in [0,1e-3]");
    return r.value();
  };

  constexpr auto sv_list = StrView::make("list");
  constexpr auto sv_atomcomposition = StrView::make("atomcomposition");
  constexpr auto sv_labels = StrView::make("labels");
  constexpr auto sv_elementfractions = StrView::make("elementfractions");
  if ( key == sv_list ) {
    if ( nargs != 0 )
      invalid("no arguments should come after: [\"ncmat\",\"list\"]");
    os<<"[\"atomcomposition\", \"labels\", \"elementfractions\"]";
  } else if ( key == sv_atomcomposition ) {
    //["ncmat","atomcomposition","RAWDATA",TEXT]: the atom composition from
    //NCMATUtils::parseAtomComposition, as {"name":..(or null),
    //"names":[..],"fractions":[..]}:
    if ( nargs != 2 || !isRaw(0) )
      invalid("correct usage: [\"ncmat\",\"atomcomposition\",\"RAWDATA\","
              "TEXT]");
    const auto r = NCMATUtils::parseAtomComposition( arg(1) );
    streamJSONDictEntry( os, "name", r.name, JSONDictPos::FIRST );
    streamJSONDictEntry( os, "names", r.composition.names );
    streamJSONDictEntry( os, "fractions", r.composition.fractions,
                         JSONDictPos::LAST );
  } else if ( key == sv_labels ) {
    //["ncmat","labels",RTOL,ROLE1,ROLE2,...]: labels of
    //the atom roles from NCMATUtils::assignLabels, each role given by its
    //composition text (as for "atomcomposition", without a name), as
    //{"labels":[..],"atomdb_lines":[..]}:
    if ( nargs < 2 )
      invalid("correct usage: [\"ncmat\",\"labels\",RTOL,ROLE1,ROLE2,...]");
    const double rtol = rtolArg( 0 );
    SmallVector<AtomComposition,6> roles;
    for ( auto i : ncrange( std::size_t(1), nargs ) ) {
      auto r = NCMATUtils::parseAtomComposition( arg(i) );
      if ( r.name.has_value() )
        invalid("roles must be given without names");
      roles.push_back( std::move( r.composition ) );
    }
    const auto r = NCMATUtils::assignLabels( roles, rtol );
    streamJSONDictEntry( os, "labels", r.labels, JSONDictPos::FIRST );
    streamJSONDictEntry( os, "atomdb_lines", r.atomdbLines,
                         JSONDictPos::LAST );
  } else if ( key == sv_elementfractions ) {
    //["ncmat","elementfractions",RTOL,HEXCOUNTS,HEXOCCUPANCIES]: fractions
    //from NCMATUtils::elementFractions (values encoded as for
    //QueryImpl::decodeHexDoubles, the counts as integral values), as
    //[{"occupancy_text":..,"fraction_text":..,"fraction":..},...]:
    if ( nargs != 3 )
      invalid("correct usage: [\"ncmat\",\"elementfractions\",RTOL,"
              "HEXCOUNTS,HEXOCCUPANCIES]");
    const double rtol = rtolArg( 0 );
    const VectD cv = QueryImpl::decodeHexDoubles( arg(1) );
    const VectD occus = QueryImpl::decodeHexDoubles( arg(2) );
    if ( cv.size() != occus.size() )
      invalid("HEXCOUNTS and HEXOCCUPANCIES must have the same length");
    //(NaN checks first, since ordered comparisons with NaN can raise
    //FE_INVALID):
    SmallVector<std::uint64_t,6> counts;
    for ( auto c : cv ) {
      if ( ncisnan( c ) || !( c >= 1.0 && c <= 9007199254740992.0 )
           || c != std::floor( c ) )
        invalid("counts must be positive integers (at most 2^53)");
      counts.push_back( static_cast<std::uint64_t>( c ) );
    }
    for ( auto o : occus )
      if ( ncisnan( o ) || !( o > 0.0 && o <= 1.0 ) )
        invalid("occupancies must be in (0,1]");
    const auto r = NCMATUtils::elementFractions( counts, occus, rtol );
    os << '[';
    for ( auto i : ncrange( r.size() ) ) {
      if ( i )
        os << ',';
      streamJSONDictEntry( os, "occupancy_text", r[i].occupancyText,
                           JSONDictPos::FIRST );
      streamJSONDictEntry( os, "fraction_text", r[i].fractionText );
      streamJSONDictEntry( os, "fraction", r[i].fraction, JSONDictPos::LAST );
    }
    os << ']';
  } else {
    invalid("unknown key");
  }
}
