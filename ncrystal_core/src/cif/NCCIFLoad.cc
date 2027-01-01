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

#include "NCrystal/internal/cif/NCCIFLoad.hh"
#include "NCrystal/internal/cif/NCCIFSetting.hh"
#include "NCrystal/internal/cif/NCCIFSites.hh"
#include "NCrystal/internal/cif/NCCIFTemperature.hh"
#include "NCrystal/internal/cif/NCCIFUtils.hh"
#include "NCrystal/internal/sgsym/NCStructRefiner.hh"
#include "NCrystal/internal/sgsym/NCSGPeriodicGrid.hh"
#include "NCrystal/internal/utils/NCLinkedGroups.hh"
#include "NCrystal/internal/utils/NCString.hh"
#include "NCrystal/internal/utils/NCMath.hh"
#include "NCCIFMerge.hh"

namespace NC = NCrystal;
namespace NCC = NCrystal::CIF;

namespace NCRYSTAL_NAMESPACE {
  namespace CIF {
    namespace {

      //Trimmed text of an optional value (empty if absent or "?" or "."):
      std::string text( const Optional<Value>& v )
      {
        if ( !v.has_value() || isNull( v.value() ) )
          return {};
        return v.value().text.trimmed().to_string();
      }
      std::string text( const Optional<TaggedValue>& v )
      {
        return v.has_value() ? text( Optional<Value>( v.value().value ) )
          : std::string();
      }

      //Non-empty trimmed texts of values:
      VectS texts( const std::vector<Value>& v )
      {
        VectS res;
        for ( auto& e : v ) {
          auto t = text( Optional<Value>( e ) );
          if ( !t.empty() )
            res.push_back( std::move( t ) );
        }
        return res;
      }

      //Digits only, as number (0 if not):
      std::uint64_t idOf( StrView s )
      {
        if ( s.empty() || !s.contains_only( "0123456789" ) )
          return 0;
        auto i = s.toInt();
        return ( i.has_value() && i.value() > 0
                 ? static_cast<std::uint64_t>( i.value() ) : 0 );
      }

      //Names joined by "; ", with any ';' in them removed (with a warning):
      std::string joinNames( const VectS& names, const char * what,
                             const CIFWarnFct& warnfct )
      {
        std::string res;
        for ( auto n : names ) {
          if ( n.find(';') != n.npos ) {
            warnfct( std::string("Removed ';' from the ") + what + " \""
                     + n + "\"" );
            n.erase( std::remove( n.begin(), n.end(), ';' ), n.end() );
          }
          if ( !res.empty() )
            res += "; ";
          res += n;
        }
        return res;
      }

      //A site, before grouping into roles:
      struct LoadedSite final : private MoveOnly {
        AtomUtils::AtomComposition composition;
        double occupancy = 1.0;
        Optional<double> uiso;
        AtomRole::Site site;
      };

      //Sites of the atoms of getAtoms, unrefined:
      std::vector<LoadedSite>
      sitesFromAtoms( const std::vector<CIFAtom>& atoms )
      {
        std::vector<LoadedSite> res;
        for ( auto& a : atoms ) {
          LoadedSite s;
          s.composition = a.composition;
          s.occupancy = a.occupancy;
          s.uiso = a.uiso;
          s.site.position = wrapFractPos( a.positions.front() );
          s.site.multiplicity = static_cast<unsigned>( a.positions.size() );
          s.site.uij = a.uij;
          s.site.sourceLabels = a.labels;
          std::sort( s.site.sourceLabels.begin(), s.site.sourceLabels.end() );
          s.site.sourceLabels.erase( std::unique( s.site.sourceLabels.begin(),
                                                  s.site.sourceLabels.end() ),
                                     s.site.sourceLabels.end() );
          res.push_back( std::move( s ) );
        }
        return res;
      }

      //Sites of the atoms of getAtoms, refined with the refiner "<name>" or
      //"<name>:<options>". Returns the sites, setting and cell. If the cell
      //did not fit the setting, the refined space group must be the same:
      struct Refined final : private MoveOnly {
        std::vector<LoadedSite> sites;
        Optional<SpaceGroup> setting;
        CellParameters cell;
      };
      Refined refineAtoms( const std::vector<CIFAtom>& atoms,
                           const SpaceGroup& setting,
                           const CellParameters& cell,
                           const std::string& refiner,
                           bool cellMisfit,
                           const CIFWarnFct& warnfct )
      {
        RefinableStructure in;
        in.cell = cell;
        in.setting = setting.settingIdx();
        //Atoms may only be merged if their compositions are equal and all or
        //none have Uiso (as mergedValues needs), so tags identify both:
        std::vector<std::pair<const AtomUtils::AtomComposition*,bool>> tagkeys;
        for ( auto& a : atoms ) {
          RefinableStructure::Atom ra;
          for ( auto& l : a.labels )
            ra.label += ( ra.label.empty() ? "" : "/" ) + l;
          unsigned ic = 0;
          while ( ic < tagkeys.size()
                  && !( *tagkeys[ic].first == a.composition
                        && tagkeys[ic].second == a.uiso.has_value() ) )
            ++ic;
          if ( ic == tagkeys.size() )
            tagkeys.emplace_back( &a.composition, a.uiso.has_value() );
          ra.tag = ic;
          ra.occupancy = a.occupancy;
          ra.uiso = a.uiso;
          const auto iatom = static_cast<unsigned>( in.atoms.size() );
          in.atoms.push_back( std::move( ra ) );
          for ( auto j : ncrange( a.positions.size() ) ) {
            RefinableStructure::Position p;
            p.atom_idx = iatom;
            p.xyz = a.positions[j];
            if ( !a.uijs.empty() )
              p.uij = vectAt( a.uijs, j );
            in.positions.push_back( p );
          }
        }
        auto r = invokeStructureRefiner( refiner, in );
        for ( auto& w : r.warnings )
          warnfct( w );
        Refined res;
        res.setting = SpaceGroup( r.setting );
        if ( cellMisfit ) {
          const auto sgno = setting.number();
          if ( res.setting.value().number() != sgno )
            NCRYSTAL_THROW2( BadInput, "The unit cell parameters are not"
                             " compatible with the space group of the CIF"
                             " data (" << sgno << "), and refining the"
                             " structure gives space group "
                             << res.setting.value().number() << ". If the"
                             " declared symmetry is trusted, try again with"
                             " a larger tolerance (tol_symprec)." );
          warnfct( "The unit cell parameters do not exactly fit the space"
                   " group of the CIF data (" + std::to_string( sgno )
                   + "), so the structure was refined to exactly consistent"
                   " cell parameters" );
        }
        res.cell = r.cell;
        for ( auto& rs : r.sites ) {
          const auto& src = vectAt( atoms, rs.sourceAtoms.front() );
          LoadedSite s;
          s.composition = src.composition;
          std::vector<MergeEntry> me;
          for ( auto isrc : rs.sourceAtoms ) {
            const auto& a = vectAt( atoms, isrc );
            me.push_back( { a.occupancy, a.uiso,
                            static_cast<double>( a.positions.size() ) } );
          }
          auto mv = mergedValues( me );
          s.occupancy = mv.first;
          s.uiso = mv.second;
          s.site.position = wrapFractPos( rs.position );
          s.site.multiplicity = rs.multiplicity;
          s.site.uij = rs.uij;
          for ( auto isrc : rs.sourceAtoms )
            for ( auto& l : vectAt( atoms, isrc ).labels )
              s.site.sourceLabels.push_back( l );
          auto& sl = s.site.sourceLabels;
          std::sort( sl.begin(), sl.end() );
          sl.erase( std::unique( sl.begin(), sl.end() ), sl.end() );
          res.sites.push_back( std::move( s ) );
        }
        return res;
      }

      //Groups of sites (indices) for a common atom role: sites with equal
      //compositions and presence of uij and uiso (each site on its own if
      //nomerge), grouped by linkedGroups on their occupancies and uiso values
      //with the tolerances relative to the values. So the groups do not
      //depend on the order of the sites, and never join values too far apart.
      //Each group is ordered by the CIF labels and positions.
      std::vector<std::vector<std::size_t>>
      siteGroups( const std::vector<LoadedSite>& sites,
                  const CIFLoadCfg& cfg )
      {
        const std::size_t n = sites.size();
        //Class of each site, by sorting:
        auto classLess = [&sites]( std::size_t i, std::size_t j )
        {
          const auto& a = sites[i];
          const auto& b = sites[j];
          const auto& na = a.composition.names;
          const auto& nb = b.composition.names;
          if ( !std::equal( na.begin(), na.end(), nb.begin(), nb.end() ) )
            return std::lexicographical_compare( na.begin(), na.end(),
                                                 nb.begin(), nb.end() );
          const auto& fa = a.composition.fractions;
          const auto& fb = b.composition.fractions;
          if ( !std::equal( fa.begin(), fa.end(), fb.begin(), fb.end() ) )
            return std::lexicographical_compare( fa.begin(), fa.end(),
                                                 fb.begin(), fb.end() );
          if ( a.site.uij.has_value() != b.site.uij.has_value() )
            return b.site.uij.has_value();
          return !a.uiso.has_value() && b.uiso.has_value();
        };
        std::vector<std::size_t> order( n ), cls( n );
        for ( auto i : ncrange( n ) )
          order[i] = i;
        std::sort( order.begin(), order.end(), classLess );
        for ( auto k : ncrange( n ) )
          cls[order[k]] = ( !k ? 0 : cls[order[k-1]]
                            + ( cfg.nomerge
                                || classLess( order[k-1], order[k] ) ) );
        VectD occu( n ), uiso( n ), occuScale( n ), uisoScale( n );
        for ( auto i : ncrange( n ) ) {
          occu[i] = sites[i].occupancy;
          uiso[i] = sites[i].uiso.has_value() ? sites[i].uiso.value() : 0.0;
          occuScale[i] = ncabs( occu[i] );
          uisoScale[i] = ncabs( uiso[i] );
        }
        const LinkVariable vars[2] = { { occu, occuScale, cfg.tol_occu },
                                       { uiso, uisoScale, cfg.tol_uij } };
        const auto grp = linkedGroups( cls, vars );
        std::vector<std::vector<std::size_t>> res;
        for ( auto i : ncrange( n ) ) {
          if ( grp[i] >= res.size() )
            res.resize( grp[i] + 1 );
          res[grp[i]].push_back( i );
        }
        auto tieLess = [&sites]( std::size_t i, std::size_t j )
        {
          const auto& a = sites[i].site;
          const auto& b = sites[j].site;
          if ( a.sourceLabels != b.sourceLabels )
            return a.sourceLabels < b.sourceLabels;
          for ( auto k : ncrange( 3 ) )
            if ( a.position[k] != b.position[k] )
              return a.position[k] < b.position[k];
          return i < j;
        };
        for ( auto& g : res )
          std::sort( g.begin(), g.end(), tieLess );
        return res;
      }

      //Group sites into atom roles (cf. siteGroups, each site its own role if
      //nomerge), with occupancy and uiso of each role averaged as in
      //mergedValues, in a stable order:
      std::vector<AtomRole> groupSites( std::vector<LoadedSite>&& sites,
                                        const CIFLoadCfg& cfg )
      {
        const auto groups = siteGroups( sites, cfg );
        std::vector<std::pair<double,Optional<double>>> values;
        for ( auto& g : groups ) {
          std::vector<MergeEntry> me;
          for ( auto i : g )
            me.push_back( { sites[i].occupancy, sites[i].uiso,
                            double( sites[i].site.multiplicity ) } );
          values.push_back( mergedValues( me ) );
        }
        //Sort key: composition (as ascending (fraction,name) pairs), number of
        //positions, uiso (-1 if none), CIF labels and representative positions
        //(sorted):
        struct Key {
          std::vector<std::pair<double,std::string>> compos;
          std::size_t npos;
          double uiso;
          VectS labels;
          std::vector<std::array<double,3>> positions;
          bool operator<( const Key& o ) const
          {
            return std::tie( compos, npos, uiso, labels, positions )
              < std::tie( o.compos, o.npos, o.uiso, o.labels, o.positions );
          }
        };
        std::vector<std::pair<Key,std::size_t>> keys;
        for ( auto ig : ncrange( groups.size() ) ) {
          const auto& g = groups[ig];
          const auto& s0 = sites[g.front()];
          Key k;
          for ( auto i : ncrange( s0.composition.names.size() ) )
            k.compos.emplace_back( s0.composition.fractions[i],
                                   s0.composition.names[i] );
          std::sort( k.compos.begin(), k.compos.end() );
          const auto& gv = values[ig].second;
          k.uiso = gv.has_value() ? gv.value() : -1.0;
          k.npos = 0;
          for ( auto i : g ) {
            const auto& site = sites[i].site;
            for ( auto& l : site.sourceLabels )
              k.labels.push_back( l );
            const auto& p = site.position;
            k.positions.push_back( { p[0], p[1], p[2] } );
            k.npos += site.multiplicity;
          }
          std::sort( k.labels.begin(), k.labels.end() );
          k.labels.erase( std::unique( k.labels.begin(), k.labels.end() ),
                          k.labels.end() );
          std::sort( k.positions.begin(), k.positions.end() );
          keys.emplace_back( std::move( k ), ig );
        }
        std::stable_sort( keys.begin(), keys.end(),
                          []( const std::pair<Key,std::size_t>& a,
                              const std::pair<Key,std::size_t>& b )
                          { return a.first < b.first; } );
        std::vector<AtomRole> res;
        for ( auto& k : keys ) {
          const auto& g = groups[k.second];
          AtomRole role;
          auto& s0 = sites[g.front()];
          const auto& gv = values[k.second];
          role.composition = s0.composition;
          role.occupancy = gv.first;
          if ( gv.second.has_value() ) {
            role.displacement.emplace();
            role.displacement.value().uiso = gv.second.value();
          }
          for ( auto i : g )
            role.sites.push_back( std::move( sites[i].site ) );
          res.push_back( std::move( role ) );
        }
        return res;
      }

      //Whether two formulas (counts by Z, the first with rounding errors)
      //have the same elements, with counts agreeing for some scaling of the
      //second within the rounding errors plus 0.5% of the sum of the two
      //counts or plus 0.005 (so proportions within about 2%, not tighter, to
      //avoid false alarms):
      bool sameProportions( const std::map<unsigned,PairDD>& f1,
                            const std::map<unsigned,double>& f2 )
      {
        if ( f1.size() != f2.size() )
          return false;
        double lo = 0.0, hi = kInfinity;//(allowed scale factors)
        auto it2 = f2.begin();
        for ( auto& e1 : f1 ) {
          if ( e1.first != it2->first )
            return false;
          const double v = e1.second.first;
          const double r = e1.second.second;
          const double a = ( it2++ )->second;
          nc_assert( v > 0.0 && a > 0.0 && r >= 0.0 );
          lo = ncmax( lo, ncmin( ( 0.995 * v - r ) / ( 1.005 * a ),
                                 ( v - r - 0.005 ) / a ) );
          hi = ncmin( hi, ncmax( ( 1.005 * v + r ) / ( 0.995 * a ),
                                 ( v + r + 0.005 ) / a ) );
        }
        return lo <= hi;
      }

      //Check the chemical formula of the CIF data (_chemical_formula_sum, if
      //present and decodable) against the roles (not remapped), with isotopes
      //counting as their elements (cf. sameProportions). A formula matching
      //only when ignoring the occupancies (each element of a role counting
      //once per position, as in formulas written by ASE) gives a warning, and
      //other mismatches an error (a warning if permissive), with a specific
      //message if only the hydrogen of the formula is missing:
      void checkFormula( BlockView b, const Optional<Value>& formula,
                         const std::vector<AtomRole>& roles,
                         CIFPermissive permissive, const CIFWarnFct& warnfct )
      {
        if ( !formula.has_value() || isNull( formula.value() ) )
          return;
        VectD rounding;
        const auto terms
          = AtomUtils::tryDecodeChemicalFormula( formula.value().text,
                                                 rounding );
        if ( !terms.has_value() )
          return;
        std::map<unsigned,PairDD> expected;
        std::map<unsigned,double> actual, actualNoOccu;
        for ( auto i : ncrange( terms.value().size() ) ) {
          auto& e = expected[ terms.value()[i].second.Z() ];
          e.first += terms.value()[i].first;
          e.second += vectAt( rounding, i );
        }
        AtomUtils::NamedCounts named;
        for ( auto& r : roles ) {
          double npos = 0.0;
          for ( auto& site : r.sites )
            npos += site.multiplicity;
          for ( auto i : ncrange( r.composition.names.size() ) ) {
            const auto& nme = r.composition.names[i];
            AtomUtils::AtomSymbol sym( nme );
            if ( !( sym.isElement() || sym.isIsotope() ) )
              return;
            const double n = npos * r.composition.fractions[i];
            actual[ sym.Z() ] += n * r.occupancy;
            actualNoOccu[ sym.Z() ] += npos;
            named.emplace_back( nme, n * r.occupancy );
          }
        }
        if ( sameProportions( expected, actual ) )
          return;
        const std::string msg
          = ( "The chemical formula of the CIF data in "
              + describeLocation( b, formula.value().line ) + " (\""
              + formula.value().text.to_string() + "\")" );
        const std::string loaded
          = ( "the loaded structure ("
              + AtomUtils::formatChemicalFormula( named ) + ")" );
        if ( sameProportions( expected, actualNoOccu ) ) {
          const auto nm = b.name();
          const bool ase = ( nm.startswith( "image" ) && nm.size() > 5
                             && nm.substr( 5 ).contains_only( "0123456789" ) );
          warnfct( msg + " only matches " + loaded + " when ignoring the site"
                   " occupancies."
                   + ( ase ? std::string( " This is typical for CIF data"
                                          " written by ASE (which names its"
                                          " data blocks like data_image0)." )
                       : std::string() ) );
          return;
        }
        std::string problem = " does not match " + loaded;
        if ( expected.count( 1 ) && !actual.count( 1 ) ) {
          auto noH = expected;
          noH.erase( 1 );
          if ( sameProportions( noH, actual ) ) {
            //Name the hydrogen isotopes of the formula (e.g. "deuterium"):
            bool has[4] = { false, false, false, false };
            for ( auto& t : terms.value() )
              if ( t.second.Z() == 1 )
                has[ t.second.isElement() ? 1 : t.second.A() ] = true;
            VectS nmes;
            const char * isonames[4] = { "", "hydrogen", "deuterium",
                                         "tritium" };
            for ( auto a : { 1, 2, 3 } )
              if ( has[a] )
                nmes.emplace_back( isonames[a] );
            nc_assert( !nmes.empty() );
            std::string names = nmes.front();
            for ( auto i : ncrange( std::size_t(1), nmes.size() ) )
              names += ( i + 1 == nmes.size() ? " and " : ", " ) + nmes[i];
            std::string cap = names;
            cap[0] = static_cast<char>( cap[0] - 'a' + 'A' );
            const bool plural = nmes.size() > 1;
            problem = ( " includes " + names + ", which "
                        + ( plural ? "are" : "is" ) + " missing in " + loaded
                        + ", probably because the " + names + " positions"
                        " were not determined. " + cap + ( plural ? " are"
                                                           : " is" )
                        + " important for neutron scattering" );
          }
        }
        if ( permissive != CIFPermissive::YES )
          NCRYSTAL_THROW2( BadInput, msg << problem
                           << " (try permissive mode to ignore this)" );
        warnfct( msg + problem + " (ignored due to permissive mode)" );
      }

      //Apply the remapping of the configuration to the roles, and return a
      //description like "D -> H, Cr -> 0.5 Fe 0.5 Ni" (empty if none):
      std::string applyRemap( std::vector<AtomRole>& roles,
                              const CIFLoadCfg& cfg )
      {
        if ( cfg.remap.empty() )
          return {};
        using RemapEntry = std::pair<std::string,
                                     const AtomUtils::AtomComposition*>;
        std::vector<RemapEntry> remap;
        for ( auto& e : cfg.remap ) {
          AtomUtils::AtomSymbol sym( e.first );
          if ( !( sym.isElement() || sym.isIsotope() ) )
            NCRYSTAL_THROW2( BadInput, "Invalid element or isotope to remap:"
                             " \""<<e.first<<"\"" );
          remap.emplace_back( sym.prettyName(), &e.second );
        }
        std::sort( remap.begin(), remap.end(),
                   []( const RemapEntry& a, const RemapEntry& b )
                   { return a.first < b.first; } );
        for ( auto i : ncrange( std::size_t(1), remap.size() ) )
          if ( remap[i].first == remap[i-1].first )
            NCRYSTAL_THROW2( BadInput, "Element or isotope remapped more than"
                             " once: \""<<remap[i].first<<"\"" );
        for ( auto& role : roles ) {
          AtomUtils::AtomComposition c;
          for ( auto i : ncrange( role.composition.names.size() ) ) {
            const auto& nme = role.composition.names[i];
            const double fr = role.composition.fractions[i];
            const AtomUtils::AtomComposition* rc = nullptr;
            for ( auto& e : remap )
              if ( e.first == nme )
                rc = e.second;
            if ( !rc ) {
              c.names.push_back( nme );
              c.fractions.push_back( fr );
              continue;
            }
            for ( auto j : ncrange( rc->names.size() ) ) {
              c.names.push_back( rc->names[j] );
              c.fractions.push_back( fr * rc->fractions[j] );
            }
          }
          role.composition = AtomUtils::normaliseAtomComposition( c );
        }
        std::string descr;
        for ( auto& e : remap ) {
          std::string cs;
          if ( e.second->names.size() == 1 ) {
            cs = e.second->names.front();
          } else {
            for ( auto j : ncrange( e.second->names.size() ) ) {
              std::ostringstream ss;
              ss << fmt( e.second->fractions[j], "%g" );
              cs += ( cs.empty() ? "" : " " ) + ss.str() + " "
                + e.second->names[j];
            }
          }
          descr += ( descr.empty() ? "" : ", " ) + e.first + " -> " + cs;
        }
        return descr;
      }
    }
  }
}

NCC::SourceMetaData NCC::getSourceMetaData( const Document& doc,
                                            const StructProvItems& items,
                                            StrView requestedDatabaseId,
                                            const CIFWarnFct& warnfct )
{
  std::uint64_t reqCod = 0, reqMP = 0;
  if ( requestedDatabaseId.has_value() && !requestedDatabaseId.empty() ) {
    if ( requestedDatabaseId.startswith( "codid::" ) )
      reqCod = idOf( requestedDatabaseId.substr( 7 ) );
    else if ( requestedDatabaseId.startswith( "mpid::" ) )
      reqMP = idOf( requestedDatabaseId.substr( 6 ) );
    if ( !reqCod && !reqMP )
      NCRYSTAL_THROW2( BadInput, "Invalid database id: \""
                       << requestedDatabaseId << "\"" );
  }
  const ProvenanceItems* p = ( items.provenanceItems.has_value()
                               ? &items.provenanceItems.value() : nullptr );
  std::uint64_t codEmbedded = 0, mpEmbedded = 0;
  if ( p ) {
    const auto cod = text( p->codDatabaseCode );
    codEmbedded = idOf( cod );
    const auto mp = text( p->mpDatabaseCode );
    if ( StrView( mp ).startswith( "mp-" ) )
      mpEmbedded = idOf( StrView( mp ).substr( 3 ) );
  }
  if ( codEmbedded && reqCod && codEmbedded != reqCod )
    warnfct( "The CIF data has COD id " + std::to_string( codEmbedded )
             + ", but " + std::to_string( reqCod ) + " was requested." );
  if ( mpEmbedded && reqMP && mpEmbedded != reqMP )
    warnfct( "The CIF data has Materials Project id mp-"
             + std::to_string( mpEmbedded ) + ", but mp-"
             + std::to_string( reqMP ) + " was requested." );
  const auto cod = reqCod ? reqCod : codEmbedded;
  const auto mpid = reqMP ? reqMP : mpEmbedded;

  SourceMetaData res;
  auto add = [&res]( const char * key, std::string value )
  {
    if ( !value.empty() )
      res.emplace_back( key, std::move( value ) );
  };
  add( "name", doc.dataSourceName().str() );
  if ( p ) {
    add( "pub_title", text( p->title ) );
    if ( p->authors.has_value() )
      add( "pub_authors", joinNames( texts( p->authors.value().values ),
                                     "author name", warnfct ) );
    add( "pub_journal", text( p->journal ) );
    add( "pub_year", text( p->year ) );
    add( "pub_doi", text( p->doi ) );
    add( "cif_creation_method", text( p->auditCreationMethod ) );
    add( "cif_creation_date", text( p->auditCreationDate ) );
    add( "cif_authors", joinNames( texts( p->auditAuthors ),
                                   "CIF author name", warnfct ) );
  }
  if ( cod )
    add( "cod_id", std::to_string( cod ) );
  if ( mpid )
    add( "mp_id", std::to_string( mpid ) );
  return res;
}

NCC::CrystalSpec NCC::loadCrystal( const Document& doc,
                                   const CIFLoadCfg& cfg )
{
  CrystalSpec res;
  const CIFWarnFct warnfct = [&res]( const std::string& w )
  {
    res.warnings.push_back( w );
  };
  if ( doc.nReplacedBytes() )
    warnfct( "CIF data in \"" + doc.dataSourceName().str() + "\" has "
             + std::to_string( doc.nReplacedBytes() ) + " byte(s) in values"
             " which are not accepted as UTF-8 text (first in line "
             + std::to_string( doc.firstReplacedLine() ) + "), and which"
             " were replaced by \"?\"" );
  const auto items = findUniqueStructProvItems( doc, cfg.permissive, warnfct,
                                                 cfg.block );
  const auto& st = items.structureItems;
  const StrView overrideSG = ( cfg.spacegroup.empty()
                               ? StrView( NullOpt )
                               : StrView( cfg.spacegroup ) );
  const auto chosen = chooseSetting( doc, st, cfg.permissive, overrideSG,
                                     warnfct );
  const auto& setting = chosen.setting;
  nc_assert_always( !cfg.refiner.empty() );
  const bool refine = ( cfg.refiner != "none" );
  auto snapped = snapCell( doc, st, setting );
  if ( !snapped.cell.has_value() && !refine )
    NCRYSTAL_THROW2( BadInput, "Unit cell not compatible with the space"
                     " group of the CIF data: " << snapped.errorMsg.value() );
  //(no higher symmetry is looked for if the setting was given, or if the
  //refiner looks for it):
  const double tolHigherSG = ( overrideSG.has_value() || refine
                               ? 0.0 : cfg.tol_symprec );
  const auto atoms = getAtoms( doc, st, chosen, cfg.permissive, cfg.tol_uij,
                               cfg.tol_occu, tolHigherSG, warnfct );
  res.sourceMetaData = getSourceMetaData( doc, items,
                                          cfg.database_id, warnfct );
  {
    auto& pv = items.provenanceItems;
    for ( auto f : { &st.formulaSum,
                     ( pv.has_value() ? &pv.value().codOriginalFormulaSum
                       : nullptr ) } )
      if ( res.sourceFormula.empty() && f && f->has_value()
           && !isNull( f->value() ) )
        res.sourceFormula = f->value().text.trimmed().to_string();
  }
  std::vector<LoadedSite> sites;
  if ( !refine ) {
    res.setting = atoms.setting;
    if ( atoms.setting != setting )
      snapped = snapCell( doc, st, atoms.setting );
    res.cell = snapped.cell.value();
    sites = sitesFromAtoms( atoms.atoms );
  } else {
    CellParameters cell;
    if ( snapped.cell.has_value() ) {
      cell = snapped.cell.value();
    } else {
      double* cp[] = { &cell.a, &cell.b, &cell.c,
                       &cell.alpha, &cell.beta, &cell.gamma };
      for ( auto i : ncrange( 6 ) ) {
        auto n = parseCIFNumber( st.cell[i].text );
        nc_assert_always( n.has_value() );//(checked by snapCell)
        *cp[i] = n.value().value;
      }
    }
    std::ostringstream refiner;
    refiner << cfg.refiner << ":tol_symprec=" << fmt( cfg.tol_symprec )
            << ";tol_uij=" << fmt( cfg.tol_uij ) << ";tol_occu="
            << fmt( cfg.tol_occu ) << ";permissive="
            << ( cfg.permissive == CIFPermissive::YES ? 1 : 0 )
            << ";quiet=" << ( cfg.quiet ? 1 : 0 );
    auto r = refineAtoms( atoms.atoms, atoms.setting, cell, refiner.str(),
                          !snapped.cell.has_value(), warnfct );
    res.setting = r.setting.value();
    res.cell = r.cell;
    sites = std::move( r.sites );
  }
  if ( res.setting.number() == 1 )
    warnfct( refine
             ? "The structure has no symmetry beyond space group 1 (P1). This"
             " is rare for real crystals and might indicate a supercell or"
             " low-precision coordinates. Be wary!"
             : ( tolHigherSG > 0.0
                 ? "The structure has space group 1 (P1). It was only checked"
                 " for higher symmetry in the same coordinates, not refined."
                 " Be wary!"
                 : "The structure has space group 1 (P1), and was not checked"
                 " for further symmetry. Be wary!" ) );
  res.roles = groupSites( std::move( sites ), cfg );
  checkFormula( st.block( doc ), st.formulaSum, res.roles, cfg.permissive,
                warnfct );
  if ( !refine )
    res.notices.push_back( "The crystal structure of the CIF data was used as"
                           " given (not refined further during the conversion"
                           " to NCMAT)." );
  const auto remapDescr = applyRemap( res.roles, cfg );
  if ( !remapDescr.empty() )
    res.notices.push_back( "With custom remappings: " + remapDescr );
  bool anyUiso = false;
  for ( auto& r : res.roles )
    anyUiso = anyUiso || r.displacement.has_value();
  if ( anyUiso ) {
    std::vector<CIFTemperatureField> fields;
    for ( auto& c : st.temperatures ) {
      fields.push_back( CIFTemperatureField{ c.tag, {} } );
      for ( auto i : ncrange( c.values.size() ) )
        fields.back().values.push_back( c.values[i].text );
    }
    const auto t = resolveUisoTemperature(
      fields,
      ( cfg.uisotemp.has_value()
        ? Optional<double>( cfg.uisotemp.value().dbl() )
        : Optional<double>() ),
      cfg.permissive, warnfct );
    if ( !t.isWarning )
      res.notices.push_back( t.comment );
    for ( auto& r : res.roles )
      if ( r.displacement.has_value() )
        r.displacement.value().temperature = Temperature{ t.temperature };
  }
  return res;
}
