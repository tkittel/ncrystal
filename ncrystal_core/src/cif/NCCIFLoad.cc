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

      bool relClose( double a, double b, double tol )
      {
        return ncabs( a - b ) <= tol * ncmax( ncabs( a ), ncabs( b ) );
      }

      //Map coordinate into [0,1) as in the Python module's _remap_fract_pos:
      double remapFract( double x )
      {
        if ( x >= -1.0 && x < 0.0 )
          x += 1.0;
        if ( x >= 1.0 && x < 2.0 )
          x -= 1.0;
        return x == 1.0 ? 0.0 : x;
      }

      //A site, before grouping into roles:
      struct LoadedSite final : private MoveOnly {
        AtomComposition composition;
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
          s.site.position = a.positions.front();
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
        //(atoms may only be merged if their compositions are equal):
        std::vector<const AtomComposition*> compositions;
        for ( auto& a : atoms ) {
          RefinableStructure::Atom ra;
          for ( auto& l : a.labels )
            ra.label += ( ra.label.empty() ? "" : "/" ) + l;
          unsigned ic = 0;
          while ( ic < compositions.size()
                  && *compositions[ic] != a.composition )
            ++ic;
          if ( ic == compositions.size() )
            compositions.push_back( &a.composition );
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
          s.site.position = Vector{ remapFract( rs.position[0] ),
                                    remapFract( rs.position[1] ),
                                    remapFract( rs.position[2] ) };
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

      //Groups of sites (indices) for a common atom role. Sites with equal
      //compositions and presence of uij and uiso are linked if their
      //occupancies and uiso values are within the tolerances, and groups of
      //linked sites are split at their largest gap (relative to the tolerance)
      //until their values spread no more than the tolerances. So the groups do
      //not depend on the order of the sites, and never join values too far
      //apart. Each group is ordered by the CIF labels and positions.
      //NOTE: Keep in sync with _group_linked in _sgsymimpl.py.
      std::vector<std::vector<std::size_t>>
      siteGroups( const std::vector<LoadedSite>& sites,
                  const CIFLoadCfg& cfg )
      {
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
        auto occu = [&sites]( std::size_t i ) { return sites[i].occupancy; };
        auto uiso = [&sites]( std::size_t i )
        {
          return sites[i].uiso.has_value() ? sites[i].uiso.value() : 0.0;
        };
        auto close = [&]( std::size_t i, std::size_t j )
        {
          return ( relClose( occu( i ), occu( j ), cfg.tol_occu )
                   && relClose( uiso( i ), uiso( j ), cfg.tol_uij ) );
        };
        //Connected components of linked sites, comparing each site only with
        //those within its own tolerance in the variable (occupancy or uiso)
        //with the fewest such pairs (each linked pair is found from its site
        //of larger value):
        auto components = [&]( const std::vector<std::size_t>& idx )
        {
          using Range = std::pair<std::size_t,std::size_t>;
          std::vector<std::size_t> best;
          std::vector<Range> bestRanges;
          std::size_t bestPairs = 0;
          for ( int ivar : { 0, 1 } ) {
            auto val = [&]( std::size_t i )
            {
              return ivar == 0 ? occu( i ) : uiso( i );
            };
            const double tol = ( ivar == 0 ? cfg.tol_occu : cfg.tol_uij );
            auto sg = idx;
            std::sort( sg.begin(), sg.end(),
                       [&val]( std::size_t i, std::size_t j )
                       { return val( i ) < val( j ); } );
            VectD vals;
            for ( auto i : sg )
              vals.push_back( val( i ) );
            std::vector<Range> ranges;
            std::size_t npairs = 0;
            for ( auto x : vals ) {
              const double w = tol * ncabs( x );
              auto lo = std::lower_bound( vals.begin(), vals.end(), x - w );
              auto hi = std::upper_bound( vals.begin(), vals.end(), x + w );
              ranges.emplace_back( lo - vals.begin(), hi - vals.begin() );
              npairs += ranges.back().second - ranges.back().first;
            }
            if ( best.empty() || npairs < bestPairs ) {
              best = std::move( sg );
              bestRanges = std::move( ranges );
              bestPairs = npairs;
            }
          }
          //Union-find over positions in best:
          std::vector<std::size_t> parent( best.size() );
          for ( auto k : ncrange( best.size() ) )
            parent[k] = k;
          auto root = [&parent]( std::size_t k )
          {
            while ( parent[k] != k )
              k = parent[k] = parent[parent[k]];
            return k;
          };
          for ( auto a : ncrange( best.size() ) ) {
            const auto& r = bestRanges[a];
            for ( auto b = r.first; b < r.second; ++b ) {
              const auto ra = root( a );
              const auto rb = root( b );
              if ( ra != rb && close( best[a], best[b] ) )
                parent[ra] = rb;
            }
          }
          std::map<std::size_t,std::vector<std::size_t>> comps;
          for ( auto k : ncrange( best.size() ) )
            comps[root( k )].push_back( best[k] );
          std::vector<std::vector<std::size_t>> res;
          for ( auto& e : comps )
            res.push_back( std::move( e.second ) );
          return res;
        };
        //Largest gap (relative to the tolerance) of a variable of group g
        //spreading more than the tolerance, as g sorted by that variable and
        //the position of the gap in it (empty if no variable spreads more):
        auto largestGap = [&]( const std::vector<std::size_t>& g )
        {
          double bestgap = -1.0;
          std::pair<std::vector<std::size_t>,std::size_t> best;
          for ( int ivar : { 0, 1 } ) {
            auto val = [&]( std::size_t i )
            {
              return ivar == 0 ? occu( i ) : uiso( i );
            };
            const double tol = ( ivar == 0 ? cfg.tol_occu : cfg.tol_uij );
            auto sg = g;
            std::stable_sort( sg.begin(), sg.end(),
                              [&val]( std::size_t i, std::size_t j )
                              { return val( i ) < val( j ); } );
            if ( relClose( val( sg.front() ), val( sg.back() ), tol ) )
              continue;
            for ( auto k : ncrange( std::size_t(1), sg.size() ) ) {
              const double a = val( sg[k-1] );
              const double b = val( sg[k] );
              const double gap = ( b - a ) / ( tol * ncmax( ncabs( a ),
                                                            ncabs( b ) ) );
              if ( gap > bestgap ) {
                bestgap = gap;
                best = { sg, k };
              }
            }
          }
          return best;
        };
        //Split idx into groups (appended to res):
        std::vector<std::vector<std::size_t>> res;
        auto split = [&]( std::vector<std::size_t> idx )
        {
          std::vector<std::vector<std::size_t>> todo;
          todo.push_back( std::move( idx ) );
          while ( !todo.empty() ) {
            auto cur = std::move( todo.back() );
            todo.pop_back();
            for ( auto& g : components( std::move( cur ) ) ) {
              auto lg = largestGap( g );
              auto& sg = lg.first;
              if ( sg.empty() ) {
                res.push_back( std::move( g ) );
                continue;
              }
              const auto mid = sg.begin() + lg.second;
              todo.emplace_back( mid, sg.end() );
              todo.emplace_back( sg.begin(), mid );
            }
          }
        };
        //Sites which may share a role (equal compositions and presence of uij
        //and uiso), and among them the sites with equal occupancy and uiso
        //(always in one group), found by sorting:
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
        auto entryLess = [&]( std::size_t i, std::size_t j )
        {
          if ( classLess( i, j ) || classLess( j, i ) )
            return classLess( i, j );
          if ( occu( i ) != occu( j ) )
            return occu( i ) < occu( j );
          return uiso( i ) < uiso( j );
        };
        std::vector<std::size_t> order( sites.size() );
        for ( auto i : ncrange( sites.size() ) )
          order[i] = i;
        std::sort( order.begin(), order.end(), entryLess );
        //Entries (representatives, with their sites) of each class:
        std::map<std::size_t,std::vector<std::size_t>> members;
        std::vector<std::vector<std::size_t>> classes;
        for ( auto k : ncrange( order.size() ) ) {
          const auto i = order[k];
          const auto prev = ( k ? order[k-1] : i );
          if ( !k || cfg.nomerge || entryLess( prev, i ) ) {
            if ( !k || cfg.nomerge || classLess( prev, i ) )
              classes.emplace_back();
            classes.back().push_back( i );
            members[i].push_back( i );
          } else {
            members[classes.back().back()].push_back( i );
          }
        }
        for ( auto& c : classes )
          split( std::move( c ) );
        //The sites of the entries of each group:
        for ( auto& g : res ) {
          std::vector<std::size_t> v;
          for ( auto e : g )
            for ( auto i : members[e] )
              v.push_back( i );
          std::sort( v.begin(), v.end(), tieLess );
          g = std::move( v );
        }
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

      //Whether two formulas (counts by Z) have the same elements in the same
      //proportions, within 1% (not tighter, to avoid false alarms):
      bool sameProportions( const std::map<unsigned,double>& f1,
                            const std::map<unsigned,double>& f2 )
      {
        if ( f1.size() != f2.size() || f1.empty() )
          return f1.size() == f2.size();
        const double scale = f1.begin()->second / f2.begin()->second;
        auto it2 = f2.begin();
        for ( auto& e1 : f1 ) {
          if ( e1.first != it2->first )
            return false;
          const double v1 = e1.second;
          const double v2 = ( it2++ )->second * scale;
          const double d = ncabs( v1 - v2 );
          if ( d > 1e-2 && d / ( ncabs( v1 ) + ncabs( v2 ) ) > 1e-2 )
            return false;
        }
        return true;
      }

      //Check the chemical formula of the CIF data (_chemical_formula_sum, if
      //present and decodable) against the roles (not remapped), with isotopes
      //counting as their elements (cf. sameProportions). A formula matching
      //only when ignoring the occupancies (each element of a role counting
      //once per position, as in formulas written by ASE) gives a warning, and
      //other mismatches an error (a warning if permissive):
      void checkFormula( BlockView b, const Optional<Value>& formula,
                         const std::vector<AtomRole>& roles,
                         CIFPermissive permissive, const CIFWarnFct& warnfct )
      {
        if ( !formula.has_value() || isNull( formula.value() ) )
          return;
        const auto terms = tryDecodeChemicalFormula( formula.value().text );
        if ( !terms.has_value() )
          return;
        std::map<unsigned,double> expected, actual, actualNoOccu;
        for ( auto& t : terms.value() )
          expected[ t.second.Z() ] += t.first;
        NamedCounts named;
        for ( auto& r : roles ) {
          double npos = 0.0;
          for ( auto& site : r.sites )
            npos += site.multiplicity;
          for ( auto i : ncrange( r.composition.names.size() ) ) {
            const auto& nme = r.composition.names[i];
            AtomSymbol sym( nme );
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
          = "the loaded structure (" + formatChemicalFormula( named ) + ")";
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
        if ( permissive != CIFPermissive::YES )
          NCRYSTAL_THROW2( BadInput, msg << " does not match " << loaded
                           << " (try permissive mode to ignore this)" );
        warnfct( msg + " does not match " + loaded + " (ignored due to"
                 " permissive mode)" );
      }

      //Apply the remapping of the configuration to the roles, and return a
      //description like "D -> H, Cr -> 0.5 Fe 0.5 Ni" (empty if none):
      std::string applyRemap( std::vector<AtomRole>& roles,
                              const CIFLoadCfg& cfg )
      {
        if ( cfg.remap.empty() )
          return {};
        std::vector<std::pair<std::string,const AtomComposition*>> remap;
        for ( auto& e : cfg.remap ) {
          AtomSymbol sym( e.first );
          if ( !( sym.isElement() || sym.isIsotope() ) )
            NCRYSTAL_THROW2( BadInput, "Invalid element or isotope to remap:"
                             " \""<<e.first<<"\"" );
          remap.emplace_back( sym.prettyName(), &e.second );
        }
        std::sort( remap.begin(), remap.end(),
                   []( const std::pair<std::string,const AtomComposition*>& a,
                       const std::pair<std::string,const AtomComposition*>& b )
                   { return a.first < b.first; } );
        for ( auto i : ncrange( std::size_t(1), remap.size() ) )
          if ( remap[i].first == remap[i-1].first )
            NCRYSTAL_THROW2( BadInput, "Element or isotope remapped more than"
                             " once: \""<<remap[i].first<<"\"" );
        for ( auto& role : roles ) {
          AtomComposition c;
          for ( auto i : ncrange( role.composition.names.size() ) ) {
            const auto& nme = role.composition.names[i];
            const double fr = role.composition.fractions[i];
            const AtomComposition* rc = nullptr;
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
          role.composition = normaliseAtomComposition( c );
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
  const auto items = findUniqueStructProvItems( doc, cfg.permissive, warnfct );
  const auto& st = items.structureItems;
  const StrView overrideSG = ( cfg.spacegroup.empty()
                               ? StrView( NullOpt )
                               : StrView( cfg.spacegroup ) );
  const auto setting = chooseSetting( doc, st, cfg.permissive, overrideSG,
                                      warnfct );
  nc_assert_always( !cfg.refiner.empty() );
  const bool refine = ( cfg.refiner != "none" );
  auto snapped = snapCell( doc, st, setting );
  if ( !snapped.cell.has_value() && !refine )
    NCRYSTAL_THROW2( BadInput, "Unit cell not compatible with the space"
                     " group of the CIF data: " << snapped.errorMsg.value() );
  //(no higher symmetry is looked for if the setting was given, or if the
  //refiner looks for it):
  const auto atoms = getAtoms( doc, st, setting, cfg.permissive, cfg.tol_uij,
                               cfg.tol_occu,
                               ( overrideSG.has_value() || refine
                                 ? 0.0 : cfg.tol_symprec ),
                               warnfct );
  res.sourceMetaData = getSourceMetaData( doc, items,
                                          cfg.database_id, warnfct );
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
             : "The structure has space group 1 (P1), and was not checked for"
             " further symmetry. Be wary!" );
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
    auto tv = [&st]( const Optional<Value>& v )
    {
      return v.has_value() ? v.value().text : StrView( NullOpt );
    };
    const auto t = resolveUisoTemperature(
      tv( st.ambientTemperature ), tv( st.measurementTemperature ),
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
