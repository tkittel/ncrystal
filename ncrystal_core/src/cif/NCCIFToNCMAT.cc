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

#include "NCrystal/internal/cif/NCCIFToNCMAT.hh"
#include "NCrystal/internal/cif/NCNCMATUtils.hh"
#include "NCrystal/internal/utils/NCNumFmt.hh"
#include "NCrystal/internal/utils/NCString.hh"

namespace NC = NCrystal;
namespace NCC = NCrystal::CIF;

namespace NCRYSTAL_NAMESPACE {
  namespace CIF {
    namespace {

      constexpr double srtol = NCMATUtils::defaultScalarRTol;

      std::string fmtNum( double x )
      {
        return fmtRelTol( x, srtol, false );
      }

      std::string fmtG( double x )
      {
        std::ostringstream ss;
        ss << fmt( x, "%g" );
        return ss.str();
      }

      std::string rtrimmed( const std::string& s )
      {
        return StrView( s ).rtrimmed().to_string();
      }

      std::string metaValue( const SourceMetaData& md, const char * key )
      {
        for ( auto& e : md )
          if ( e.first == key )
            return e.second;
        return {};
      }

      //Word-wrapped lines of text, at most width chars unless a word is longer:
      VectS wrapLines( StrView text, std::size_t width )
      {
        WordWrapCfg cfg;
        cfg.colwidth = width;
        std::ostringstream ss;
        streamWrappedText( ss, text, cfg );
        const std::string wrapped = ss.str();
        VectS res;
        for ( auto& l : StrView( wrapped ).splitTrimmedNoEmpty( '\n' ) )
          res.push_back( l.to_string() );
        return res;
      }

      //Keep at most nlines parts and nch characters (cutting the first part
      //if needed), with a last part telling how many characters were hidden:
      void limitParts( VectS& parts, std::size_t nlines, std::size_t nch )
      {
        nc_assert( nlines >= 2 && nch >= 1 );
        std::size_t ntot = 0;
        for ( auto& p : parts )
          ntot += p.size();
        if ( parts.size() <= nlines && ntot <= nch )
          return;
        VectS kept;
        std::string hidden;
        std::size_t n = 0;
        for ( auto& p : parts ) {
          if ( hidden.empty() && kept.size() + 1 < nlines
               && n + p.size() <= nch ) {
            kept.push_back( p );
            n += p.size();
          } else if ( kept.empty() ) {
            kept.push_back( p.substr( 0, nch ) );
            hidden = p.substr( nch );
          } else {
            hidden += ( hidden.empty() ? "" : " " ) + p;
          }
        }
        kept.push_back( "<" + std::to_string( hidden.size() )
                        + " more characters hidden>" );
        parts = std::move( kept );
      }

      //Comment lines listing the warnings (identical ones once, with their
      //count), wrapped, each with at most 10 lines. Stops with a note on the
      //hidden warnings before exceeding ~5000 characters in total:
      VectS warningsBlock( const VectS& warnings )
      {
        constexpr std::size_t nlinesmax = 10;
        constexpr std::size_t nchmax = 5000;
        VectS ll;
        if ( warnings.empty() )
          return ll;
        ll.push_back( "Notice: The following WARNINGS were emitted when"
                      " loading the CIF data:" );
        ll.push_back( "" );
        //Distinct warnings in order of first appearance, with counts:
        std::map<std::string,std::size_t> index;
        std::vector<std::pair<std::string,std::size_t>> distinct;
        for ( auto& w : warnings ) {
          auto it = index.emplace( w, distinct.size() );
          if ( it.second )
            distinct.emplace_back( w, 1 );
          else
            ++vectAt( distinct, it.first->second ).second;
        }
        std::size_t nch = 0;
        for ( auto i : ncrange( distinct.size() ) ) {
          const auto& d = distinct[i];
          const std::string s0 = ( d.second == 1 ? std::string( "  " )
                                   : "  (" + std::to_string( d.second )
                                   + "x) " ) + "NCrystalWarning :";
          //(80 columns incl. the "# " of comments, at least 50 for text):
          const std::size_t textwidth
            = ( s0.size() + 53 < 80 ? 80 - 3 - s0.size() : 50 );
          VectS parts;
          for ( auto& m : StrView( d.first ).splitTrimmedNoEmpty( '\n' ) )
            for ( auto& p : wrapLines( m, textwidth ) )
              parts.push_back( p );
          limitParts( parts, nlinesmax,
                      std::numeric_limits<std::size_t>::max() );
          std::size_t n = 0;
          for ( auto& p : parts )
            n += s0.size() + 1 + p.size();
          if ( nch + n > nchmax ) {
            if ( i > 0 ) {
              std::size_t nhidden = 0;
              for ( auto k : ncrange( i, distinct.size() ) )
                nhidden += distinct[k].second;
              ll.push_back( "  <" + std::to_string( nhidden ) + " more"
                            + ( nhidden == 1 ? " warning" : " warnings" )
                            + " hidden>" );
              break;
            }
            //A single huge warning is cut to fit:
            const std::size_t overhead = ( s0.size() + 1 ) * nlinesmax + 40;
            limitParts( parts, nlinesmax,
                        nchmax > overhead + 1 ? nchmax - overhead : 1 );
          }
          for ( auto k : ncrange( parts.size() ) ) {
            ll.push_back( ( k == 0 ? s0 : std::string( s0.size(), ' ' ) )
                          + " " + parts[k] );
            nch += ll.back().size();
          }
        }
        return ll;
      }

      //Crystal system, as in the header line of NCMAT data:
      const char * crystalSystemName( unsigned sgno )
      {
        return ( sgno >= 195 ? "cubic"
                 : sgno >= 168 ? "hexagonal"
                 : sgno >= 143 ? "trigonal"
                 : sgno >= 75 ? "tetragonal"
                 : sgno >= 16 ? "orthorhombic"
                 : sgno >= 3 ? "monoclinic" : "triclinic" );
      }

      //Atom counts per unit cell of the elements and isotopes (sorted by
      //name):
      NamedCounts atomCounts( const CrystalSpec& spec )
      {
        NamedCounts res;
        for ( auto& r : spec.roles ) {
          std::uint64_t n = 0;
          for ( auto& s : r.sites )
            n += s.multiplicity;
          for ( auto i : ncrange( r.composition.names.size() ) ) {
            const double v = ( static_cast<double>( n )
                               * r.composition.fractions[i] ) * r.occupancy;
            const auto& name = r.composition.names[i];
            auto it = std::find_if( res.begin(), res.end(),
                                    [&name]( const std::pair<std::string,
                                             double>& e )
                                    { return e.first == name; } );
            if ( it == res.end() )
              res.emplace_back( name, v );
            else
              it->second += v;
          }
        }
        std::sort( res.begin(), res.end() );
        return res;
      }

      //Value of a coordinate text like ".25" or "1/3":
      double textValue( const std::string& t )
      {
        const auto i = t.find( '/' );
        if ( i == std::string::npos )
          return str2dbl( t );
        const StrView sv( t );
        return str2dbl( sv.substr( 0, i ) ) / str2dbl( sv.substr( i + 1 ) );
      }

      std::uint64_t roleCount( const AtomRole& r )
      {
        std::uint64_t n = 0;
        for ( auto& s : r.sites )
          n += s.multiplicity;
        return n;
      }
    }
  }
}

NC::VectS NCC::describeSourceMetaData( const SourceMetaData& md )
{
  auto get = [&md]( const char * key ) -> std::string
  {
    for ( auto& e : md )
      if ( e.first == key )
        return e.second;
    return {};
  };
  auto names = []( const std::string& s )
  {
    VectS res;
    using SKE = StrView::SplitKeepEmpty;
    for ( auto& e : StrView( s ).split<8,SKE::No>( ';' ) )
      res.push_back( e.trimmed().to_string() );
    return res;
  };
  VectS ll;
  const auto title = get( "pub_title" );
  const VectS authors = names( get( "pub_authors" ) );
  const auto journal = get( "pub_journal" );
  const auto year = get( "pub_year" );
  const auto doi = get( "pub_doi" );
  std::string a;
  if ( authors.size() == 1 )
    a = authors.front();
  else if ( authors.size() == 2 )
    a = authors.front() + " and " + authors.back();
  else if ( !authors.empty() )
    a = authors.front() + ", et al.";
  if ( !title.empty() )
    ll.push_back( "\"" + title + "\"" );
  if ( !journal.empty() && !year.empty() && a.empty() )
    a = "<unknown authors>";
  const std::string jy = ( !journal.empty() && !year.empty()
                           ? journal + ", " + year
                           : ( !journal.empty() ? journal : year ) );
  if ( !a.empty() )
    ll.push_back( !jy.empty() ? a + " [" + jy + "]"
                  : ( authors.size() == 1 ? "Author: " : "Authors: " )
                    + a );
  if ( !doi.empty() )
    ll.push_back( "DOI: https://dx.doi.org/" + doi );
  const auto method = get( "cif_creation_method" );
  const auto date = get( "cif_creation_date" );
  std::string auditAuthors;
  for ( auto& e : names( get( "cif_authors" ) ) )
    auditAuthors += ( auditAuthors.empty() ? "" : ", " ) + e;
  if ( !method.empty() )
    ll.push_back( "CIF creation method: " + method );
  if ( !date.empty() )
    ll.push_back( "CIF creation date: " + date );
  if ( !auditAuthors.empty() )
    ll.push_back( "CIF created by: " + auditAuthors );
  const auto cod = get( "cod_id" );
  if ( !cod.empty() ) {
    ll.push_back( "Crystallography Open Database entry " + cod );
    ll.push_back( "https://www.crystallography.net/cod/" + cod + ".html" );
  }
  const auto mp = get( "mp_id" );
  if ( !mp.empty() ) {
    ll.push_back( "The Materials Project" );
    ll.push_back( "https://www.materialsproject.org/materials/mp-" + mp );
  }
  VectS res;
  for ( auto& l : ll ) {
    std::size_t b = 0;
    while ( true ) {
      const auto e = l.find_first_of( "\r\n", b );
      res.push_back(
        StrView( l ).substr( b, e == std::string::npos ? std::string::npos
                             : e - b ).rtrimmed().to_string() );
      if ( e == std::string::npos )
        break;
      b = e + ( ( l[e] == '\r' && e + 1 < l.size() && l[e+1] == '\n' )
                ? 2 : 1 );
    }
  }
  return res;
}

NC::VectS NCC::headerComments( const CrystalSpec& spec, StrView prefix )
{
  VectS ll;
  const auto counts = atomCounts( spec );
  ll.push_back( formatChemicalFormula( counts ) + " ("
                + crystalSystemName( spec.setting.number() ) + ", SG-"
                + std::to_string( spec.setting.number() ) + ")" );
  ll.push_back( "" );
  std::string apc;
  for ( auto& e : counts )
    apc += ( apc.empty() ? "" : "+" ) + fmtG( e.second ) + "x" + e.first;
  ll.push_back( "Atoms per unit cell: " + apc );
  ll.push_back( "" );
  for ( auto& l : headerSourceComments( spec ) )
    ll.push_back( std::move( l ) );
  for ( auto& l : ll )
    l = rtrimmed( prefix.has_value() ? prefix.to_string() + l : l );
  return ll;
}

NC::VectS NCC::headerSourceComments( const CrystalSpec& spec,
                                     StrView prefix )
{
  VectS ll;
  //The source (with any remapping noted):
  constexpr auto remapPrefix = StrView::make( "With custom remappings: " );
  std::string remap;
  VectS notices;
  for ( auto& n : spec.notices ) {
    if ( StrView( n ).startswith( remapPrefix ) )
      remap = n.substr( remapPrefix.size() );
    else
      notices.push_back( n );
  }
  VectS descr = describeSourceMetaData( spec.sourceMetaData );
  if ( descr.empty() ) {
    const auto name = metaValue( spec.sourceMetaData, "name" );
    descr.push_back( name.empty() ? std::string( "Anonymous CIF data" )
                     : "CIF data: " + name );
  }
  if ( !remap.empty() ) {
    const auto cod = metaValue( spec.sourceMetaData, "cod_id" );
    const auto mp = metaValue( spec.sourceMetaData, "mp_id" );
    const std::string codUrl = ( cod.empty() ? std::string()
                                 : "https://www.crystallography.net/cod/"
                                 + cod + ".html" );
    const std::string mpUrl = ( mp.empty() ? std::string()
                                : "https://www.materialsproject.org/materials"
                                "/mp-" + mp );
    auto has = [&descr]( const std::string& url ) {
      return !url.empty()
        && std::find( descr.begin(), descr.end(), url ) != descr.end();
    };
    const std::string url = ( has( codUrl ) ? codUrl
                              : ( has( mpUrl ) ? mpUrl : std::string() ) );
    if ( url.empty() ) {
      descr.push_back( "" );
      descr.push_back( "Note: With custom remappings: " + remap );
    } else {
      for ( auto& e : descr )
        strreplace( e, url, url + " [with " + remap + "]" );
    }
  }
  ll.push_back( "Crystal structure from:" );
  ll.push_back( "" );
  for ( auto& e : descr )
    ll.push_back( "  " + e );
  ll.push_back( "" );
  //Notices (separated by empty lines) and warnings:
  for ( auto& n : notices ) {
    if ( !ll.back().empty() )
      ll.push_back( "" );
    const auto nl = wrapLines( n, 70 );
    for ( auto i : ncrange( nl.size() ) )
      ll.push_back( ( i ? "        " : "NOTICE: " ) + nl[i] );
  }
  if ( !ll.back().empty() )
    ll.push_back( "" );
  for ( auto& l : warningsBlock( spec.warnings ) )
    ll.push_back( l );
  while ( !ll.empty() && ll.back().empty() )
    ll.pop_back();
  for ( auto& l : ll )
    l = rtrimmed( prefix.has_value() ? prefix.to_string() + l : l );
  return ll;
}

std::string NCC::writeNCMAT( const CrystalSpec& spec, const CIFLoadCfg& cfg )
{
  const unsigned sgno = spec.setting.number();
  const auto& sym = SGSymmetry::get( spec.setting );
  const auto& c = spec.cell;
  //Labels and @ATOMDB lines:
  std::vector<AtomComposition> compos;
  for ( auto& r : spec.roles )
    compos.push_back( r.composition );
  const auto labels = NCMATUtils::assignLabels( compos );
  //Element fractions and occupancy texts:
  std::vector<std::uint64_t> counts;
  VectD occus;
  for ( auto& r : spec.roles ) {
    counts.push_back( roleCount( r ) );
    occus.push_back( r.occupancy );
  }
  const auto fracs = NCMATUtils::elementFractions( counts, occus );

  std::ostringstream out;
  out << "NCMAT v8\n# Autogenerated by NCrystal\n#\n";
  VectS comments = headerComments( spec, "# " );
  unsigned nfallback = 0;
  for ( auto& r : spec.roles )
    if ( !r.displacement.has_value() )
      ++nfallback;
  if ( nfallback ) {
    if ( comments.back() != "#" )
      comments.push_back( "#" );
    comments.push_back( std::string( "# WARNING: Fallback (dummy) Debye"
                                     " temperature " )
                        + ( nfallback > 1 ? "values were" : "value was" )
                        + " used for " + std::to_string( nfallback ) + " atom"
                        + ( nfallback > 1 ? "s" : "" ) + "!" );
    comments.push_back( "#" );
  }
  for ( auto& l : comments )
    out << l << '\n';
  if ( comments.back() != "#" )
    out << "#\n";

  //@CELL and @SPACEGROUP:
  std::string sa = fmtNum( c.a ), sb = fmtNum( c.b ), sc = fmtNum( c.c );
  if ( sgno >= 195 ) {
    if ( !( sa == sb && sb == sc && c.alpha == 90.0 && c.beta == 90.0
            && c.gamma == 90.0 ) )
      NCRYSTAL_THROW2(BadInput,"Invalid lattice parameters for cubic"
                      " spacegroup ("<<sgno<<")");
    out << "@CELL\n  cubic " << sa << '\n';
  } else {
    if ( sa == sb ) {
      sb = "!!";
      if ( sc == sa )
        sc = "!!";
    } else if ( sb == sc ) {
      sc = "!!";
    }
    out << "@CELL\n  lengths " << sa << ' ' << sb << ' ' << sc
        << "\n  angles " << fmtNum( c.alpha ) << ' ' << fmtNum( c.beta )
        << ' ' << fmtNum( c.gamma ) << '\n';
  }
  out << "@SPACEGROUP\n  " << spec.setting.toString() << '\n';

  //@ATOMSITES, with the sites snapped to their site symmetry (positions and
  //uij), sorted naturally by label and then by the values of the texts:
  const auto metric = UijUtils::cellMetric( c.a, c.b, c.c,
                                            c.alpha, c.beta, c.gamma );
  struct Entry {
    std::size_t role;
    Vector pos;
    Optional<UijUtils::Uij> uij;
  };
  std::vector<Entry> entries;
  VectD coords, uijvals;
  for ( auto ir : ncrange( spec.roles.size() ) ) {
    const auto& r = spec.roles[ir];
    bool anyUij = false, allUij = true;
    for ( auto& s : r.sites ) {
      anyUij = anyUij || s.uij.has_value();
      allUij = allUij && s.uij.has_value();
    }
    for ( auto& s : r.sites ) {
      Entry e;
      e.role = ir;
      auto wrap = []( double x ) {
        double v = x - std::floor( x );
        return ( v >= 1.0 || v == 0.0 ) ? 0.0 : v;
      };
      const Vector p( wrap( s.position[0] ), wrap( s.position[1] ),
                      wrap( s.position[2] ) );
      const auto orbit = expandSiteToOrbit( sym, c, p, r.occupancy,
                                            SGSiteTolerances::strict() );
      e.pos = orbit.positions.front();
      if ( anyUij && allUij ) {
        std::ostringstream descr;
        descr << '"' << labels.labels[ir] << "\" (" << fmt( p.x(), "%.6g" )
              << ", " << fmt( p.y(), "%.6g" ) << ", " << fmt( p.z(), "%.6g" )
              << ")";
        e.uij = UijUtils::snapUstdToSiteSymmetry( sym, metric, e.pos,
                                                  s.uij.value(),
                                                  descr.str(), 0.05 );
        for ( auto v : e.uij.value() )
          uijvals.push_back( v );
      }
      for ( auto i : ncrange( 3 ) )
        coords.push_back( e.pos[i] );
      entries.push_back( std::move( e ) );
    }
  }
  VectS fpos;
  for ( auto x : coords )
    fpos.push_back( SgFmt::fractionalCoordinate( x, srtol ) );
  const VectS fuij = ( uijvals.empty() ? VectS()
                       : fmtRelTolVector( uijvals, srtol, false, false ) );
  struct Line {
    std::string label;
    double x, y, z;
    std::string text;
  };
  std::vector<Line> lines;
  std::size_t iuij = 0;
  for ( auto i : ncrange( entries.size() ) ) {
    const auto& e = entries[i];
    Line l;
    l.label = labels.labels[e.role];
    l.x = textValue( fpos[3*i] );
    l.y = textValue( fpos[3*i+1] );
    l.z = textValue( fpos[3*i+2] );
    l.text = ( l.label + ' ' + fpos[3*i] + ' ' + fpos[3*i+1] + ' '
               + fpos[3*i+2] );
    if ( e.uij.has_value() ) {
      l.text += " uij";
      for ( auto k : ncrange( 6 ) )
        l.text += ' ' + fuij[iuij + k];
      iuij += 6;
    }
    lines.push_back( std::move( l ) );
  }
  std::stable_sort( lines.begin(), lines.end(),
                    []( const Line& a, const Line& b )
                    {
                      if ( a.label != b.label )
                        return cmpNatural( a.label, b.label );
                      return ( std::tie( a.x, a.y, a.z, a.text )
                               < std::tie( b.x, b.y, b.z, b.text ) );
                    } );
  out << "@ATOMSITES\n";
  for ( auto& l : lines )
    out << "  " << l.text << '\n';

  //@ATOMOCCUPANCIES:
  bool anyOccu = false;
  for ( auto i : ncrange( spec.roles.size() ) ) {
    if ( spec.roles[i].occupancy == 1.0 )
      continue;
    if ( !anyOccu )
      out << "@ATOMOCCUPANCIES\n";
    anyOccu = true;
    out << "  " << labels.labels[i] << ' ' << fracs[i].occupancyText << '\n';
  }

  //@ATOMDB:
  if ( !cfg.atomdata.empty() || !labels.atomdbLines.empty() ) {
    out << "@ATOMDB\n";
    for ( auto& l : cfg.atomdata )
      out << "  " << l << '\n';
    for ( auto& l : labels.atomdbLines )
      out << "  " << l << '\n';
  }

  //@DYNINFO:
  for ( auto i : ncrange( spec.roles.size() ) ) {
    const auto& r = spec.roles[i];
    out << "@DYNINFO\n";
    if ( !r.displacement.has_value() )
      out << "  # WARNING: Using fallback Debye temperature value!\n";
    out << "  element " << labels.labels[i] << "\n  fraction "
        << fracs[i].fractionText << "\n  type vdosdebye\n";
    if ( r.displacement.has_value() ) {
      const auto& d = r.displacement.value();
      out << "  msd " << fmtNum( d.uiso ) << " at_temperature "
          << fmtNum( d.temperature.dbl() ) << '\n';
    } else {
      out << "  debye_temp " << fmtNum( cfg.fallbackdt.dbl() ) << '\n';
    }
  }
  return out.str();
}

std::string NCC::suggestNCMATFileName( const CrystalSpec& spec )
{
  std::string res = ( "autogen_" + formatChemicalFormula( atomCounts( spec ) )
                      + "_sg" + std::to_string( spec.setting.number() ) );
  const auto cod = metaValue( spec.sourceMetaData, "cod_id" );
  if ( !cod.empty() )
    res += "_cod" + cod;
  const auto mp = metaValue( spec.sourceMetaData, "mp_id" );
  if ( !mp.empty() )
    res += "_mp" + mp;
  return res + ".ncmat";
}
