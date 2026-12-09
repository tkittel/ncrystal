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

#include "NCrystal/internal/cif/NCCIFTemperature.hh"
#include "NCrystal/internal/cif/NCCIFUtils.hh"

namespace NC = NCrystal;
namespace NCC = NCrystal::CIF;

namespace NCRYSTAL_NAMESPACE {
  namespace CIF {
    namespace {
      constexpr double tmin = 0.1;
      constexpr double tmax = 3000.0;
      constexpr double tfallback = 293.0;

      //Whether values are within a fraction of the largest:
      bool within( double a, double b, double frac )
      {
        return ncabs( a - b ) < frac * ncmax( a, b );
      }
      bool consistent( double a, double b )
      {
        return within( a, b, 0.05 );
      }

      //A field with its values (rows "?" or "." excluded), printed like
      //'"100"' or '"100", "?", "298"' (all rows), and their numbers if
      //valid temperatures:
      struct Field {
        std::string name;
        std::string value;
        std::vector<StrView> given;
        bool someUnknown = false;
        bool valid = false;
        double lo = 0.0, hi = 0.0, mean = 0.0;
        bool multi() const { return given.size() > 1; }
      };
      Field makeField( const CIFTemperatureField& e )
      {
        Field f;
        f.name = e.tag.to_string();
        for ( auto& v : e.values ) {
          f.value += ( f.value.empty() ? "\"" : ", \"" ) + v.to_string()
            + "\"";
          if ( v == "?" || v == "." )
            f.someUnknown = true;
          else
            f.given.push_back( v );
        }
        StableSum sum;
        f.valid = !f.given.empty();
        for ( auto i : ncrange( f.given.size() ) ) {
          const auto x = parseCIFNumber( f.given[i] );
          const double T = ( x.has_value() ? x.value().value : -1.0 );
          f.valid = f.valid && T >= tmin && T <= tmax;
          f.lo = ( i ? ncmin( f.lo, T ) : T );
          f.hi = ( i ? ncmax( f.hi, T ) : T );
          sum.add( T );
        }
        if ( f.valid )
          f.mean = sum.sum() / static_cast<double>( f.given.size() );
        return f;
      }
    }
  }
}

NCC::CIFUisoTemperature
NCC::resolveUisoTemperature( const std::vector<CIFTemperatureField>& fields,
                             Optional<double> chosen, CIFPermissive perm,
                             const CIFWarnFct& warnfct )
{
#ifndef NDEBUG
  nc_assert_always( bool(warnfct) );
#endif
  const bool permissive = ( perm == CIFPermissive::YES );
  std::vector<Field> present;
  for ( auto& e : fields ) {
    auto f = makeField( e );
    if ( !f.given.empty() )
      present.push_back( std::move( f ) );
  }
  const std::string head = ( "When converting CIF to NCMAT, the Uiso (msd)"
                             " values in the CIF data were" );
  auto quoted = []( const Field& f ) {
    return f.name + " (" + f.value + ")";
  };
  auto cfield = []( const Field& f ) {
    return f.name + " CIF field (" + f.value + ")";
  };

  if ( chosen.has_value() ) {
    const double T = chosen.value();
    if ( !( T >= tmin && T <= tmax ) )
      NCRYSTAL_THROW2( BadInput, "Invalid temperature chosen for the Uiso"
                       " (msd) values: " << fmt( T ) << "K (must be at least "
                       << fmt( tmin ) << "K and at most " << fmt( tmax )
                       << "K)." );
    std::string s = ( head + " explicitly chosen to be associated with a"
                      " temperature of " + dbl2shortstr( T ).to_string()
                      + "K" );
    if ( present.size() == 1 && !present.front().multi() ) {
      s += ( ", overriding the " + present.front().name
             + " CIF field (" + present.front().value + ")" );
    } else if ( !present.empty() ) {
      bool ok = true;
      for ( auto& f : present )
        ok = ( ok && f.valid && consistent( f.lo, f.hi )
               && consistent( f.mean, present.front().mean ) );
      s += std::string( ", overriding the " ) + ( ok ? "" : "inconsistent " );
      for ( auto i : ncrange( present.size() ) )
        s += ( i == 0 ? "" : ( i + 1 == present.size() ? " and " : ", " ) )
          + quoted( present[i] );
      s += ( present.size() == 1 ? " CIF field" : " CIF fields" );
    }
    return { T, s + ".", false };
  }

  VectS notes;
  bool isWarning = false;
  //(the remedy for the user):
  const std::string specify = ( "Specify the temperature of the Uiso (msd)"
                                " values explicitly, or try permissive mode"
                                " to " );
  std::vector<const Field*> valid;
  for ( auto& f : present ) {
    const char * rows = ( f.multi() ? " has values which are not valid"
                          " temperatures" : " is not a valid temperature" );
    if ( !f.valid ) {
      if ( !permissive )
        NCRYSTAL_THROW2( BadInput, "The " << cfield( f ) << rows << ". "
                         << specify << "ignore it." );
      warnfct( "The " + cfield( f ) + rows + " and is ignored (accepted due"
               " to permissive mode)." );
      notes.push_back( "The " + cfield( f ) + rows + " and was ignored,"
                       " which was only accepted because the conversion was"
                       " done in permissive mode." );
      isWarning = true;
      continue;
    }
    valid.push_back( &f );
    if ( f.someUnknown ) {
      warnfct( "Some values of the " + cfield( f ) + " are unknown, so the"
               " other values are used." );
      notes.push_back( "Some values of the " + cfield( f ) + " were"
                       " unknown, so the other values were used." );
      isWarning = true;
    }
    if ( !f.multi() || consistent( f.lo, f.hi ) )
      continue;
    const std::string Tm = dbl2shortstr( f.mean ).to_string();
    if ( within( f.lo, f.hi, 0.3 ) ) {
      warnfct( "The values of the " + cfield( f ) + " differ by more than"
               " 5%, so their average (" + Tm + "K) is used." );
      notes.push_back( "The values of the " + cfield( f ) + " differed by"
                       " more than 5%." );
      isWarning = true;
      continue;
    }
    if ( !permissive )
      NCRYSTAL_THROW2( BadInput, "The values of the " << cfield( f )
                       << " differ by more than 30%, so it is unclear with"
                       " which temperature the Uiso (msd) values are"
                       " associated. " << specify << "use their average ("
                       << Tm << "K)." );
    warnfct( "The values of the " + cfield( f ) + " differ by more than 30%,"
             " so their average (" + Tm + "K) is used (accepted due to"
             " permissive mode)." );
    notes.push_back( "The values of the " + cfield( f ) + " differed by more"
                     " than 30%, which was only accepted because the"
                     " conversion was done in permissive mode." );
    isWarning = true;
  }
  auto joined = [&notes]( std::string s ) {
    for ( auto& n : notes )
      s += " " + n;
    return s;
  };
  if ( valid.empty() ) {
    const char * v = ( notes.empty() ? "" : "valid " );
    const std::string tf = dbl2shortstr( tfallback ).to_string();
    warnfct( std::string( "The CIF data specifies no " ) + v + "temperature,"
             " so its Uiso (msd) values are assumed to be associated with a"
             " fallback temperature of " + tf + "K. Specify the"
             " temperature explicitly, as this is likely wrong." );
    return { tfallback,
             joined( head + " assumed to be associated with a fallback"
                     " temperature of " + tf + "K, since the CIF"
                     " data specified no " + v + "temperature. This is likely"
                     " wrong." ),
             true };
  }
  const Field& f0 = *valid.front();
  const double T = f0.mean;
  const std::string Ts = dbl2shortstr( T ).to_string();
  const std::string s = ( head + " assumed to be associated with a"
                          " temperature of " + Ts + "K, based on the "
                          + ( f0.multi() ? "average of the " : "" )
                          + f0.name + " CIF field (" + f0.value + ")." );
  for ( auto it = std::next( valid.begin() ); it != valid.end(); ++it ) {
    const Field& f = **it;
    if ( consistent( T, f.mean ) ) {
      notes.insert( notes.begin(), "The " + f.name
                    + " CIF field (" + f.value + ") was consistent with"
                    " this (less than 5% different)." );
      continue;
    }
    if ( !permissive )
      NCRYSTAL_THROW2( BadInput, "The " << quoted( f0 ) << " and "
                       << quoted( f ) << " CIF fields are inconsistent, so it"
                       " is unclear with which temperature the Uiso (msd)"
                       " values are associated. Specify the temperature"
                       " explicitly, or try permissive mode to use the "
                       << f0.name << " value." );
    warnfct( "The " + quoted( f0 ) + " and " + quoted( f ) + " CIF fields"
             " are inconsistent, so the Uiso (msd) values are assumed to be"
             " associated with a temperature of " + Ts + "K, based on"
             " the former (accepted due to permissive mode)." );
    notes.insert( notes.begin(), "The " + f.name + " CIF"
                  " field differed (" + f.value + "), an inconsistency"
                  " which was only accepted because the conversion was done"
                  " in permissive mode." );
    isWarning = true;
  }
  return { T, joined( s ), isWarning };
}
