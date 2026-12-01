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
#include "NCrystal/internal/utils/NCMath.hh"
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

    //Sequential reading of encoded values, throwing BadInput on invalid data:
    class Reader final {
    public:
      Reader( Span<const double> data ) : m_data(data) {}
      double dbl()
      {
        if ( m_i >= m_data.size() )
          NCRYSTAL_THROW(BadInput,"Invalid structure data (too short)");
        return m_data[m_i++];
      }
      double finite()
      {
        double v = dbl();
        if ( !std::isfinite( v ) )
          NCRYSTAL_THROW(BadInput,"Invalid structure data (non-finite value)");
        return v;
      }
      unsigned index( std::size_t n )
      {
        double v = dbl();
        if ( !( v >= 0.0 && v < static_cast<double>( n ) )
             || v != std::floor( v ) )
          NCRYSTAL_THROW2(BadInput,"Invalid structure data (invalid index or"
                          " count: "<<v<<")");
        return static_cast<unsigned>( v );
      }
      bool atEnd() const { return m_i == m_data.size(); }
    private:
      Span<const double> m_data;
      std::size_t m_i = 0;
    };

    //Max number of atoms or positions (to keep counts sane):
    constexpr std::size_t maxEntries = 10000000;

    void checkLabel( const std::string& lbl )
    {
      if ( lbl.empty() || lbl.find_first_of(" \t\n\r\v\f\a") != lbl.npos )
        NCRYSTAL_THROW2(BadInput,"Invalid atom label for structure"
                        " refinement: \""<<lbl<<"\"");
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

NC::StructureRefinerFct NC::getStructureRefinerOrThrow( StrView name )
{
  auto fct = getStructureRefiner( name );
  if ( !fct.has_value() )
    NCRYSTAL_THROW2(BadInput,"No structure refiner named \""<<name
                    <<"\" is available");
  return std::move( fct.value() );
}

NC::VectD NC::encodeRefinableStructure( const RefinableStructure& s )
{
  constexpr double nan = std::numeric_limits<double>::quiet_NaN();
  VectD res;
  res.reserve( 9 + 3 * s.atoms.size() + 10 * s.positions.size() );
  res.push_back( s.setting.has_value() ? s.setting.value().get() : 0.0 );
  const auto& c = s.cell;
  for ( auto v : { c.a, c.b, c.c, c.alpha, c.beta, c.gamma } )
    res.push_back( v );
  res.push_back( static_cast<double>( s.atoms.size() ) );
  for ( auto& a : s.atoms ) {
    res.push_back( a.composition_idx );
    res.push_back( a.occupancy );
    res.push_back( a.uiso.has_value() ? a.uiso.value() : nan );
  }
  res.push_back( static_cast<double>( s.positions.size() ) );
  for ( auto& p : s.positions ) {
    res.push_back( p.atom_idx );
    for ( auto v : p.xyz )
      res.push_back( v );
    for ( auto i : ncrange( 6 ) )
      res.push_back( p.uij.has_value() ? p.uij.value()[i] : nan );
  }
  return res;
}

namespace NCRYSTAL_NAMESPACE {
  namespace {
    RefinableStructure readStructure( Reader& r, const VectS& labels )
    {
      RefinableStructure s;
      const double sett = r.dbl();
      if ( sett != 0.0 ) {
        if ( !( sett >= 1.0 && sett <= 530.0 ) || sett != std::floor( sett ) )
          NCRYSTAL_THROW(BadInput,"Invalid structure data (invalid setting)");
        s.setting = SpaceGroupSettingIdx{
          static_cast<std::uint16_t>( sett ) };
      }
      s.cell.a = r.finite();
      s.cell.b = r.finite();
      s.cell.c = r.finite();
      s.cell.alpha = r.finite();
      s.cell.beta = r.finite();
      s.cell.gamma = r.finite();
      const auto natoms = r.index( maxEntries );
      if ( !labels.empty() && labels.size() != natoms )
        NCRYSTAL_THROW(BadInput,"Invalid structure data (number of labels"
                       " differs from number of atoms)");
      s.atoms.reserve( natoms );
      for ( auto i : ncrange( natoms ) ) {
        RefinableStructure::Atom a;
        if ( !labels.empty() ) {
          a.label = vectAt( labels, i );
          checkLabel( a.label );
        }
        a.composition_idx = r.index( maxEntries );
        a.occupancy = r.finite();
        const double u = r.dbl();
        if ( !std::isnan( u ) ) {
          if ( !std::isfinite( u ) )
            NCRYSTAL_THROW(BadInput,"Invalid structure data (uiso)");
          a.uiso = u;
        }
        s.atoms.push_back( std::move( a ) );
      }
      const auto npos = r.index( maxEntries );
      s.positions.reserve( npos );
      while ( s.positions.size() < npos ) {
        RefinableStructure::Position p;
        p.atom_idx = r.index( natoms );
        p.xyz = Vector{ r.finite(), r.finite(), r.finite() };
        std::array<double,6> u;
        unsigned nnan = 0;
        for ( auto& e : u ) {
          e = r.dbl();
          if ( std::isnan( e ) )
            ++nnan;
          else if ( !std::isfinite( e ) )
            NCRYSTAL_THROW(BadInput,"Invalid structure data (uij)");
        }
        if ( nnan != 0 && nnan != 6 )
          NCRYSTAL_THROW(BadInput,"Invalid structure data (incomplete uij)");
        if ( nnan == 0 )
          p.uij = u;
        s.positions.push_back( p );
      }
      return s;
    }
  }
}

NC::RefinableStructure NC::decodeRefinableStructure( Span<const double> data,
                                                     const VectS& labels )
{
  Reader r( data );
  auto s = readStructure( r, labels );
  if ( !r.atEnd() )
    NCRYSTAL_THROW(BadInput,"Invalid structure data (too long)");
  return s;
}

NC::RefinementResult NC::decodeRefinementResult( Span<const double> data,
                                                 const RefinableStructure& in,
                                                 VectS warnings )
{
  Reader r( data );
  RefinementResult res;
  res.structure = readStructure( r, {} );
  res.sourceAtoms.reserve( res.structure.atoms.size() );
  for ( auto& a : res.structure.atoms ) {
    const auto n = r.index( in.atoms.size() + 1 );
    if ( n == 0 )
      NCRYSTAL_THROW(BadInput,"Invalid structure data (atom without source"
                     " atoms)");
    std::vector<unsigned> src;
    src.reserve( n );
    while ( src.size() < n )
      src.push_back( r.index( in.atoms.size() ) );
    a.label = vectAt( in.atoms, src.front() ).label;
    res.sourceAtoms.push_back( std::move( src ) );
  }
  if ( !r.atEnd() )
    NCRYSTAL_THROW(BadInput,"Invalid structure data (too long)");
  res.warnings = std::move( warnings );
  return res;
}
