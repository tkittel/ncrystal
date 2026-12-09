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

#include "NCrystal/internal/sgsym/NCStructRefiner.hh"
#include "NCrystal/internal/sgsym/NCSGPeriodicGrid.hh"
#include "NCrystal/internal/utils/NCMath.hh"
#include "NCrystal/internal/utils/NCString.hh"
#include <map>

namespace NC = NCrystal;

namespace NCRYSTAL_NAMESPACE {
  namespace {
    struct StructureRefinerDB {
      std::mutex mtx;
      std::map<std::string,StructureRefinerFct> fcts;
    };
    StructureRefinerDB& structureRefinerDB()
    {
      static StructureRefinerDB db;
      return db;
    }

    //Max number of atoms, positions or sites (to keep counts sane):
    constexpr std::size_t maxEntries = 10000000;

    //Sequential reading of encoded values, throwing BadInput on invalid data:
    class Reader final {
    public:
      Reader( Span<const double> data ) : m_data(data) {}
      double finite()
      {
        if ( m_i >= m_data.size() )
          NCRYSTAL_THROW(BadInput,"Invalid structure data (too short)");
        const double v = m_data[m_i++];
        if ( !std::isfinite( v ) )
          NCRYSTAL_THROW(BadInput,"Invalid structure data (non-finite value)");
        return v;
      }
      unsigned index( std::size_t n )
      {
        const double v = finite();
        if ( !( v >= 0.0 && v < static_cast<double>( n ) )
             || v != std::floor( v ) )
          NCRYSTAL_THROW2(BadInput,"Invalid structure data (invalid index or"
                          " count: "<<v<<")");
        return static_cast<unsigned>( v );
      }
      Optional<std::array<double,6>> uij()
      {
        std::array<double,6> u;
        bool any = false;
        for ( auto& e : u ) {
          e = finite();
          any = any || e != 0.0;
        }
        return any ? Optional<std::array<double,6>>( u ) : NullOpt;
      }
      //A count of entries with at least minValues values each, throwing if
      //the remaining data is too short for them:
      unsigned count( std::size_t minValues )
      {
        nc_assert( minValues > 0 );
        const auto n = index( maxEntries );
        if ( n > ( m_data.size() - m_i ) / minValues )
          NCRYSTAL_THROW(BadInput,"Invalid structure data (too short)");
        return n;
      }
      bool atEnd() const { return m_i == m_data.size(); }
    private:
      Span<const double> m_data;
      std::size_t m_i = 0;
    };

    void pushUij( VectD& v, const Optional<std::array<double,6>>& uij )
    {
      for ( auto i : ncrange( 6 ) )
        v.push_back( uij.has_value() ? uij.value()[i] : 0.0 );
    }

    CellParameters readCell( Reader& r )
    {
      CellParameters c;
      c.a = r.finite();
      c.b = r.finite();
      c.c = r.finite();
      c.alpha = r.finite();
      c.beta = r.finite();
      c.gamma = r.finite();
      return c;
    }

    SpaceGroupSettingIdx readSetting( Reader& r )
    {
      const double v = r.finite();
      if ( !( v >= 1.0 && v <= 530.0 ) || v != std::floor( v ) )
        NCRYSTAL_THROW(BadInput,"Invalid structure data (invalid setting)");
      return SpaceGroupSettingIdx{ static_cast<std::uint16_t>( v ) };
    }

    bool validCell( const CellParameters& c )
    {
      for ( auto x : { c.a, c.b, c.c } )
        if ( !( std::isfinite( x ) && x > 0.0 ) )
          return false;
      for ( auto x : { c.alpha, c.beta, c.gamma } )
        if ( !( std::isfinite( x ) && x > 0.0 && x < 180.0 ) )
          return false;
      return true;
    }

    bool finiteVector( const Vector& v )
    {
      return ( std::isfinite( v[0] ) && std::isfinite( v[1] )
               && std::isfinite( v[2] ) );
    }

    bool finiteUij( const Optional<std::array<double,6>>& u )
    {
      if ( !u.has_value() )
        return true;
      for ( auto x : u.value() )
        if ( !std::isfinite( x ) )
          return false;
      return true;
    }

    //Throws BadInput if the input structure is invalid:
    void checkInput( const RefinableStructure& s )
    {
      auto bad = []( const char * what )
      {
        NCRYSTAL_THROW2(BadInput,"Invalid structure for refinement ("
                        <<what<<")");
      };
      if ( !validCell( s.cell ) )
        bad( "cell parameters" );
      if ( s.atoms.empty() )
        bad( "no atoms" );
      for ( auto& a : s.atoms ) {
        if ( a.label.empty() )
          bad( "empty label" );
        for ( char ch : a.label )
          if ( isWhiteSpace( ch ) )
            bad( "label with whitespace" );
        if ( !( a.occupancy > 0.0 && a.occupancy <= 1.0 ) )
          bad( "occupancy" );
        if ( a.uiso.has_value() && !( std::isfinite( a.uiso.value() )
                                      && a.uiso.value() > 0.0 ) )
          bad( "uiso" );
      }
      std::vector<bool> used( s.atoms.size(), false );
      for ( auto& p : s.positions ) {
        if ( p.atom_idx >= s.atoms.size() )
          bad( "atom index" );
        if ( !finiteVector( p.xyz ) || !finiteUij( p.uij ) )
          bad( "non-finite position or uij" );
        used[p.atom_idx] = true;
      }
      for ( bool u : used )
        if ( !u )
          bad( "atom without positions" );
    }

    //Throws BadInput if the output of a refiner is invalid for its input:
    void checkOutput( StrView name, const RefinableStructure& in,
                      const RefinementResult& res )
    {
      auto bad = [name]( const std::string& what )
      {
        NCRYSTAL_THROW2(BadInput,"Structure refiner \""<<name<<"\" returned"
                        " an invalid structure ("<<what<<")");
      };
      if ( !validCell( res.cell ) )
        bad( "cell parameters" );
      if ( res.sites.empty() )
        bad( "no sites" );
      const auto& sym = SGSymmetry::get( SpaceGroup( res.setting ) );
      const auto tol = SGSiteTolerances::lenient();
      std::vector<bool> used( in.atoms.size(), false );
      for ( auto& site : res.sites ) {
        if ( !finiteVector( site.position ) || !finiteUij( site.uij ) )
          bad( "non-finite position or uij" );
        if ( site.sourceAtoms.empty() )
          bad( "site without source atoms" );
        for ( auto i : site.sourceAtoms ) {
          if ( i >= in.atoms.size() )
            bad( "source atom index" );
          if ( vectAt( in.atoms, i ).tag
               != vectAt( in.atoms, site.sourceAtoms.front() ).tag )
            bad( "source atoms with different tags" );
          used[i] = true;
        }
        const auto m = siteMultiplicity( sym, res.cell, site.position, tol );
        if ( site.multiplicity != m )
          bad( "multiplicity " + std::to_string( site.multiplicity )
               + " of a site with multiplicity " + std::to_string( m ) );
      }
      for ( bool u : used )
        if ( !u )
          bad( "input atom missing" );
      //No two sites in the same orbit (occupancy 0: no split site check), by
      //looking for coinciding positions of different orbits in a grid:
      constexpr double eps = 1e-6;
      std::vector<Vector> all;
      std::vector<std::size_t> siteOf;
      for ( auto i : ncrange( res.sites.size() ) ) {
        const auto orbit = expandSiteToOrbit( sym, res.cell,
                                              vectAt( res.sites, i ).position,
                                              0.0, tol );
        for ( auto& p : orbit.positions ) {
          all.push_back( p );
          siteOf.push_back( i );
        }
      }
      const unsigned ncells = gridCells( all.size(), eps );
      const PeriodicGrid grid( all, { ncells, ncells, ncells } );
      for ( auto i : ncrange( all.size() ) ) {
        const auto& p = vectAt( all, i );
        const auto si = vectAt( siteOf, i );
        grid.visitNear( p, eps, [&]( unsigned j )
        {
          const auto& q = vectAt( all, j );
          if ( vectAt( siteOf, j ) != si
               && ncabs( ncminusround( q.x() - p.x() ) ) < eps
               && ncabs( ncminusround( q.y() - p.y() ) ) < eps
               && ncabs( ncminusround( q.z() - p.z() ) ) < eps )
            bad( "several sites in the same orbit" );
          return false;
        } );
      }
    }
  }
}

void NC::registerStructureRefiner( std::string name, StructureRefinerFct fct )
{
  if ( name.empty() || name.find('\a') != name.npos )
    NCRYSTAL_THROW2(BadInput,"Invalid structure refiner name: \""<<name<<"\"");
  auto& db = structureRefinerDB();
  NCRYSTAL_LOCK_GUARD(db.mtx);
  if ( fct )
    db.fcts[std::move(name)] = std::move(fct);
  else
    db.fcts.erase( name );
}

NC::Optional<NC::StructureRefinerFct> NC::getStructureRefiner( StrView name )
{
  auto& db = structureRefinerDB();
  NCRYSTAL_LOCK_GUARD(db.mtx);
  auto it = db.fcts.find( name.to_string() );
  if ( it == db.fcts.end() )
    return NullOpt;
  return it->second;
}

NC::RefinementResult NC::invokeStructureRefiner( StrView refiner,
                                                 const RefinableStructure& in )
{
  const auto icolon = refiner.find( ':' );
  const auto name = refiner.substr( 0, icolon );
  const auto options = ( icolon == StrView::npos ? std::string()
                         : refiner.substr( icolon + 1 ).to_string() );
  auto fct = getStructureRefiner( name );
  if ( !fct.has_value() )
    NCRYSTAL_THROW2(BadInput,"No structure refiner named \""<<name
                    <<"\" is available");
  checkInput( in );
  auto res = fct.value()( in, options );
  checkOutput( name, in, res );
  return res;
}

NC::VectD NC::encodeRefinableStructure( const RefinableStructure& s )
{
  VectD res;
  res.reserve( 9 + 3 * s.atoms.size() + 10 * s.positions.size() );
  res.push_back( s.setting.has_value() ? s.setting.value().get() : 0.0 );
  const auto& c = s.cell;
  for ( auto v : { c.a, c.b, c.c, c.alpha, c.beta, c.gamma } )
    res.push_back( v );
  res.push_back( static_cast<double>( s.atoms.size() ) );
  for ( auto& a : s.atoms ) {
    res.push_back( a.tag );
    res.push_back( a.occupancy );
    res.push_back( a.uiso.has_value() ? a.uiso.value() : 0.0 );
  }
  res.push_back( static_cast<double>( s.positions.size() ) );
  for ( auto& p : s.positions ) {
    res.push_back( p.atom_idx );
    for ( auto v : p.xyz )
      res.push_back( v );
    pushUij( res, p.uij );
  }
  return res;
}

NC::RefinableStructure NC::decodeRefinableStructure( Span<const double> data,
                                                     const VectS& labels )
{
  Reader r( data );
  RefinableStructure s;
  if ( !data.empty() && data[0] == 0.0 )
    r.finite();//(no setting)
  else
    s.setting = readSetting( r );
  s.cell = readCell( r );
  const auto natoms = r.count( 3 );
  if ( labels.size() != natoms )
    NCRYSTAL_THROW(BadInput,"Invalid structure data (number of labels"
                   " differs from number of atoms)");
  s.atoms.reserve( natoms );
  for ( auto i : ncrange( natoms ) ) {
    RefinableStructure::Atom a;
    a.label = vectAt( labels, i );
    a.tag = r.index( maxEntries );
    a.occupancy = r.finite();
    const double u = r.finite();
    if ( u != 0.0 )
      a.uiso = u;
    s.atoms.push_back( std::move( a ) );
  }
  const auto npos = r.count( 10 );
  s.positions.reserve( npos );
  while ( s.positions.size() < npos ) {
    RefinableStructure::Position p;
    p.atom_idx = r.index( natoms );
    p.xyz = Vector{ r.finite(), r.finite(), r.finite() };
    p.uij = r.uij();
    s.positions.push_back( p );
  }
  if ( !r.atEnd() )
    NCRYSTAL_THROW(BadInput,"Invalid structure data (too long)");
  return s;
}

NC::RefinementResult NC::decodeRefinementResult( Span<const double> data,
                                                 VectS warnings )
{
  Reader r( data );
  RefinementResult res;
  res.setting = readSetting( r );
  res.cell = readCell( r );
  const auto nsites = r.count( 11 );
  res.sites.reserve( nsites );
  while ( res.sites.size() < nsites ) {
    RefinementResult::Site site;
    site.position = Vector{ r.finite(), r.finite(), r.finite() };
    site.multiplicity = r.index( maxEntries );
    site.uij = r.uij();
    const auto nsrc = r.count( 1 );
    site.sourceAtoms.reserve( nsrc );
    while ( site.sourceAtoms.size() < nsrc )
      site.sourceAtoms.push_back( r.index( maxEntries ) );
    res.sites.push_back( std::move( site ) );
  }
  if ( !r.atEnd() )
    NCRYSTAL_THROW(BadInput,"Invalid structure data (too long)");
  res.warnings = std::move( warnings );
  return res;
}
