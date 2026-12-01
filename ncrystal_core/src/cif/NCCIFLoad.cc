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

      //A site with all positions of its orbit, before grouping into roles:
      struct LoadedSite final : private MoveOnly {
        AtomComposition composition;
        double occupancy = 1.0;
        Optional<double> uiso;
        AtomRole::Site site;
        std::vector<Vector> positions;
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
          s.positions = a.positions;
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
        const auto icolon = refiner.find(':');
        const std::string name = refiner.substr( 0, icolon );
        const std::string options = ( icolon == refiner.npos ? std::string()
                                      : refiner.substr( icolon + 1 ) );
        auto fct = getStructureRefinerOrThrow( name );
        RefinableStructure in;
        in.cell = cell;
        in.setting = setting.settingIdx();
        std::vector<const AtomComposition*> compositions;
        for ( auto& a : atoms ) {
          RefinableStructure::Atom ra;
          for ( auto& l : a.labels )
            ra.label += ( ra.label.empty() ? "" : "+" ) + l;
          unsigned ic = 0;
          while ( ic < compositions.size()
                  && *compositions[ic] != a.composition )
            ++ic;
          if ( ic == compositions.size() )
            compositions.push_back( &a.composition );
          ra.composition_idx = ic;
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
        auto r = fct( in, options );
        for ( auto& w : r.warnings )
          warnfct( w );
        const auto& st = r.structure;
        if ( !st.setting.has_value() )
          NCRYSTAL_THROW2( BadInput, "Structure refiner \""<<name<<"\" did not"
                           " provide a space group setting" );
        Refined res;
        res.setting = SpaceGroup( st.setting.value() );
        if ( cellMisfit ) {
          const auto sgno = setting.number();
          if ( res.setting.value().number() != sgno )
            NCRYSTAL_THROW2( BadInput, "The unit cell parameters are not"
                             " compatible with the space group of the CIF"
                             " data (" << sgno << "), and refining the"
                             " structure gives space group "
                             << res.setting.value().number() << ". If the"
                             " declared symmetry is trusted, try again with"
                             " a larger tolerance (tol)." );
          warnfct( "The unit cell parameters do not exactly fit the space"
                   " group of the CIF data (" + std::to_string( sgno )
                   + "), so the structure was refined to exactly consistent"
                   " cell parameters" );
        }
        res.cell = st.cell;
        const auto& sym = SGSymmetry::get( res.setting.value() );
        for ( auto ia : ncrange( st.atoms.size() ) ) {
          const auto& a = st.atoms[ia];
          std::vector<const RefinableStructure::Position*> pp;
          for ( auto& p : st.positions )
            if ( p.atom_idx == ia )
              pp.push_back( &p );
          std::vector<Vector> xyz;
          for ( auto p : pp )
            xyz.push_back( p->xyz );
          VectS labels;
          for ( auto isrc : vectAt( r.sourceAtoms, ia ) )
            for ( auto& l : vectAt( atoms, isrc ).labels )
              labels.push_back( l );
          std::sort( labels.begin(), labels.end() );
          labels.erase( std::unique( labels.begin(), labels.end() ),
                        labels.end() );
          const auto& srcatoms = vectAt( r.sourceAtoms, ia );
          const auto& src = vectAt( atoms, srcatoms.front() );
          const auto orbits
            = groupPositionsIntoOrbits( sym, res.cell, xyz, a.occupancy,
                                        SGSiteTolerances::lenient() );
          for ( auto& orbit : orbits ) {
            LoadedSite s;
            s.composition = src.composition;
            s.occupancy = a.occupancy;
            s.uiso = a.uiso;
            const auto& rep = *vectAt( pp, orbit.front() );
            s.site.position = Vector{ remapFract( rep.xyz[0] ),
                                      remapFract( rep.xyz[1] ),
                                      remapFract( rep.xyz[2] ) };
            s.site.multiplicity = static_cast<unsigned>( orbit.size() );
            s.site.uij = rep.uij;
            s.site.sourceLabels = labels;
            for ( auto i : orbit )
              s.positions.push_back( vectAt( xyz, i ) );
            res.sites.push_back( std::move( s ) );
          }
        }
        return res;
      }

      //Group sites into atom roles (equivalent sites in a common role if
      //allowMerge), sorted as by the Python module's _impl_group_sites:
      std::vector<AtomRole> groupSites( std::vector<LoadedSite>&& sites,
                                        const CIFLoadCfg& cfg )
      {
        auto same = [&cfg]( const LoadedSite& a, const LoadedSite& b )
        {
          return ( a.composition == b.composition
                   && a.site.uij.has_value() == b.site.uij.has_value()
                   && relClose( a.occupancy, b.occupancy, cfg.tolOccu )
                   && a.uiso.has_value() == b.uiso.has_value()
                   && ( !a.uiso.has_value()
                        || relClose( a.uiso.value(), b.uiso.value(),
                                     cfg.tolUij ) ) );
        };
        //Groups, each joining the first group whose first site is the same:
        std::vector<std::vector<std::size_t>> groups;
        for ( auto i : ncrange( sites.size() ) ) {
          bool found = false;
          if ( cfg.allowMerge ) {
            for ( auto& g : groups ) {
              if ( same( sites[g.front()], sites[i] ) ) {
                g.push_back( i );
                found = true;
                break;
              }
            }
          }
          if ( !found )
            groups.push_back( { i } );
        }
        //Sort key: composition (as ascending (fraction,name) pairs), number of
        //positions, uiso (-1 if none), CIF labels and positions (sorted):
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
          k.uiso = s0.uiso.has_value() ? s0.uiso.value() : -1.0;
          for ( auto i : g ) {
            for ( auto& l : sites[i].site.sourceLabels )
              k.labels.push_back( l );
            for ( auto& p : sites[i].positions )
              k.positions.push_back( { p[0], p[1], p[2] } );
          }
          std::sort( k.labels.begin(), k.labels.end() );
          k.labels.erase( std::unique( k.labels.begin(), k.labels.end() ),
                          k.labels.end() );
          std::sort( k.positions.begin(), k.positions.end() );
          k.npos = k.positions.size();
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
          role.composition = s0.composition;
          role.occupancy = s0.occupancy;
          if ( s0.uiso.has_value() ) {
            role.displacement.emplace();
            role.displacement.value().uiso = s0.uiso.value();
          }
          for ( auto i : g )
            role.sites.push_back( std::move( sites[i].site ) );
          res.push_back( std::move( role ) );
        }
        return res;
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
    warnfct( "Embedded CODID " + std::to_string( codEmbedded ) + " is"
             " different than requested " + std::to_string( reqCod ) + "!" );
  if ( mpEmbedded && reqMP && mpEmbedded != reqMP )
    warnfct( "Embedded MPID " + std::to_string( mpEmbedded ) + " is"
             " different than requested " + std::to_string( reqMP ) + "!" );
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
  const StrView overrideSG = ( cfg.overrideSpacegroup.empty()
                               ? StrView( NullOpt )
                               : StrView( cfg.overrideSpacegroup ) );
  const auto setting = chooseSetting( doc, st, cfg.permissive, overrideSG,
                                      warnfct );
  const bool refine = !cfg.refiner.empty();
  auto snapped = snapCell( doc, st, setting );
  if ( !snapped.cell.has_value() && !refine )
    NCRYSTAL_THROW2( BadInput, "Unit cell not compatible with the space"
                     " group of the CIF data: " << snapped.errorMsg.value() );
  //(no higher symmetry is looked for if the setting was given, or if the
  //refiner looks for it):
  const auto atoms = getAtoms( doc, st, setting, cfg.permissive, cfg.tolUij,
                               ( overrideSG.has_value() || refine
                                 ? 0.0 : cfg.tolSymprec ),
                               warnfct );
  res.sourceMetaData = getSourceMetaData( doc, items,
                                          cfg.requestedDatabaseId, warnfct );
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
    auto r = refineAtoms( atoms.atoms, atoms.setting, cell, cfg.refiner,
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
      ( cfg.overrideUisoTemperature.has_value()
        ? Optional<double>( cfg.overrideUisoTemperature.value().dbl() )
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
