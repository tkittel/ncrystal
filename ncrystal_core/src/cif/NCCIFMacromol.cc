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

#include "NCrystal/internal/cif/NCCIFMacromol.hh"
#include "NCrystal/internal/cif/NCCIFUtils.hh"
#include <map>
#include <set>

namespace NC = NCrystal;
namespace NCC = NCrystal::CIF;

namespace NCRYSTAL_NAMESPACE {
  namespace CIF {
    namespace {

      //The number of H bound to carbon in each of the 20 standard amino
      //acids, counted from their structural formulas (e.g. 4 in alanine: one
      //on the alpha carbon and three in the methyl group). It does not
      //depend on the protonation state:
      struct AminoAcid {
        StrView name;
        unsigned nCH;
      };
      constexpr AminoAcid s_aminoAcids[] = {
        { StrView::make("ALA"), 4 }, { StrView::make("ARG"), 7 },
        { StrView::make("ASN"), 3 }, { StrView::make("ASP"), 3 },
        { StrView::make("CYS"), 3 }, { StrView::make("GLN"), 5 },
        { StrView::make("GLU"), 5 }, { StrView::make("GLY"), 2 },
        { StrView::make("HIS"), 5 }, { StrView::make("ILE"), 10 },
        { StrView::make("LEU"), 10 }, { StrView::make("LYS"), 9 },
        { StrView::make("MET"), 8 }, { StrView::make("PHE"), 8 },
        { StrView::make("PRO"), 7 }, { StrView::make("SER"), 3 },
        { StrView::make("THR"), 5 }, { StrView::make("TRP"), 8 },
        { StrView::make("TYR"), 7 }, { StrView::make("VAL"), 8 }
      };

      //Text of an optional column value, empty if absent, "?" or ".":
      StrView optText( const ValueColumn& c, std::size_t i )
      {
        if ( c.empty() || isNull( c[i] ) )
          return StrView::make("");
        return c[i].text;
      }

      double number( const Value& v, BlockView b, const char * what )
      {
        const auto x = parseCIFNumber( v.text );
        if ( !x.has_value() || !std::isfinite( x.value().value ) )
          NCRYSTAL_THROW2( BadInput, "Invalid " << what << " (\"" << v.text
                           << "\") in " << describeLocation( b, v.line ) );
        return x.value().value;
      }

      //E.g. "1 water molecule lacks" or "3 water molecules lack":
      std::string count( std::size_t n, const char * noun,
                         const char * verb1, const char * verbn )
      {
        return ( std::to_string( n ) + " " + noun + ( n == 1 ? "" : "s" )
                 + " " + ( n == 1 ? verb1 : verbn ) );
      }

      //"A", "A and B", or "A, B, and C":
      std::string joinList( const std::vector<std::string>& v )
      {
        std::string res;
        for ( auto i : ncrange( v.size() ) ) {
          if ( i )
            res += ( v.size() == 2 ? " and "
                     : ( i + 1 == v.size() ? ", and " : ", " ) );
          res += v[i];
        }
        return res;
      }

      //The fractionalisation matrix and vector, checked against the cell:
      struct Transform {
        double m[3][3];
        double v[3];
      };
      Transform getTransform( BlockView b, const StructureItems& s )
      {
        const auto& mm = s.macromolecular.value();
        const char * what = "value of _atom_sites.fract_transf_matrix or"
          " fract_transf_vector";
        Transform t;
        for ( auto i : ncrange( 9 ) )
          t.m[i/3][i%3] = number( mm.fractTransf[i], b, what );
        for ( auto i : ncrange( 3 ) )
          t.v[i] = number( mm.fractTransf[9+i], b, what );
        const auto& m = t.m;
        //(the inverse, whose columns are the cell vectors):
        const double det = ( m[0][0] * ( m[1][1] * m[2][2] - m[1][2] * m[2][1] )
                             - m[0][1] * ( m[1][0] * m[2][2]
                                           - m[1][2] * m[2][0] )
                             + m[0][2] * ( m[1][0] * m[2][1]
                                           - m[1][1] * m[2][0] ) );
        bool ok = ( det > 0.0 );
        if ( ok ) {
          Vector col[3];
          for ( auto j : ncrange( 3 ) ) {
            const auto j1 = ( j + 1 ) % 3;
            const auto j2 = ( j + 2 ) % 3;
            for ( auto i : ncrange( 3 ) ) {
              const auto i1 = ( i + 1 ) % 3;
              const auto i2 = ( i + 2 ) % 3;
              col[j][i] = ( m[j1][i1] * m[j2][i2] - m[j1][i2] * m[j2][i1] )
                / det;
            }
          }
          double cell[6];
          for ( auto i : ncrange( 6 ) )
            cell[i] = number( s.cell[i], b, "cell parameter" );
          for ( auto i : ncrange( 3 ) ) {
            const double len = col[i].mag();
            ok = ok && ncabs( len - cell[i] ) <= 5e-3 * cell[i];
            const auto& u = col[( i + 1 ) % 3];
            const auto& w = col[( i + 2 ) % 3];
            const double ang = std::acos( ncclamp( u.dot( w ) / ( u.mag()
                                                                  * w.mag() ),
                                                   -1.0, 1.0 ) ) * kToDeg;
            ok = ok && ncabs( ang - cell[3+i] ) <= 0.1;
          }
        }
        if ( !ok )
          NCRYSTAL_THROW2( BadInput, "The fractionalisation matrix"
                           " (_atom_sites.fract_transf_matrix) of the"
                           " macromolecular CIF data in " << describeLocation(
                             b, mm.fractTransf[0].line ) << " does not fit"
                           " its unit cell" );
        return t;
      }
    }
  }
}

NCC::MacromolecularSites
NCC::getMacromolecularSites( const Document& doc, const StructureItems& s,
                             const CIFWarnFct& warnfct )
{
#ifndef NDEBUG
  nc_assert_always( bool(warnfct) );
  nc_assert_always( s.macromolecular.has_value() );
#endif
  const auto b = s.block( doc );
  const auto& mm = s.macromolecular.value();
  const auto n = mm.cartX.size();
  const std::string where = describeLocation( b );

  {
    //(an error at the second distinct model):
    StrView model;
    for ( auto i : ncrange( n ) ) {
      const auto t = optText( mm.model, i );
      if ( t.empty() )
        continue;
      if ( model.empty() )
        model = t;
      else if ( t != model )
        NCRYSTAL_THROW2( BadInput, "The macromolecular CIF data in " << where
                         << " has several models"
                         " (_atom_site.pdbx_PDB_model_num), which is not"
                         " supported" );
    }
  }
  const auto tf = getTransform( b, s );

  MacromolecularSites res;
  res.labels.reserve( n );
  res.positions.reserve( n );
  //Residues (chain, number, insertion code and type) in data order, with
  //their H or D atom names (D as H) of positive occupancy, those of each
  //alternative position (label_alt_id) apart, and their other atom names:
  struct Residue {
    std::string comp;
    std::set<std::string> hnames, others;
    std::map<std::string,std::set<std::string>> althnames;
    //The fewest H names in any alternative (shared ones included):
    std::size_t nH() const
    {
      if ( althnames.empty() )
        return hnames.size();
      std::size_t res = std::numeric_limits<std::size_t>::max();
      for ( auto& e : althnames ) {
        std::size_t nalt = hnames.size();
        for ( auto& nm : e.second )
          nalt += ( hnames.count( nm ) ? 0 : 1 );
        res = ncmin( res, nalt );
      }
      return res;
    }
  };
  std::map<std::string,std::size_t> resIdx;
  std::vector<Residue> residues;
  std::size_t nOcc0 = 0;
  for ( auto i : ncrange( n ) ) {
    const auto asym = optText( mm.asym, i );
    const auto comp = mm.comp[i].text;
    const auto seq = optText( mm.seq, i );
    const auto ins = optText( mm.insCode, i );
    const auto atom = mm.atom[i].text;
    const auto alt = optText( mm.altId, i );
    std::string resname = ( comp.to_string() + seq.to_string()
                            + ins.to_string() );
    std::string lbl = ( ( asym.empty() ? std::string("?") : asym.to_string() )
                        + ":" + resname + ":" + atom.to_string() );
    if ( !alt.empty() )
      lbl += ":" + alt.to_string();
    double xyz[3];
    const ValueColumn* cc[3] = { &mm.cartX, &mm.cartY, &mm.cartZ };
    for ( auto j : ncrange( 3 ) )
      xyz[j] = number( (*cc[j])[i], b, "Cartesian coordinate" );
    double f[3];
    for ( auto j : ncrange( 3 ) )
      f[j] = ( tf.m[j][0] * xyz[0] + tf.m[j][1] * xyz[1]
               + tf.m[j][2] * xyz[2] + tf.v[j] );
    res.positions.emplace_back( f[0], f[1], f[2] );

    double occ = 1.0;
    const auto occtext = optText( s.sites.occupancy, i );
    if ( !occtext.empty() ) {
      const auto x = parseCIFNumber( occtext );
      if ( x.has_value() )//(invalid values are errors later)
        occ = x.value().value;
    }
    if ( occ == 0.0 )
      ++nOcc0;
    const std::string key = ( asym.to_string() + '\n' + resname );
    auto it = resIdx.find( key );
    if ( it == resIdx.end() ) {
      it = resIdx.emplace( key, residues.size() ).first;
      residues.emplace_back();
      residues.back().comp = comp.to_string();
      for ( auto& c : residues.back().comp )
        if ( c >= 'a' && c <= 'z' )
          c = static_cast<char>( c - 'a' + 'A' );
    }
    auto& r = residues[it->second];
    auto& hnames = ( alt.empty() ? r.hnames
                     : r.althnames[alt.to_string()] );
    const auto el = elementFromCIFTypeSymbol( s.sites.typeSymbol[i].text );
    if ( el.has_value() && el.value().Z == 1 ) {
      if ( occ > 0.0 ) {
        std::string nm = atom.to_string();
        if ( !nm.empty() && ( nm.front() == 'D' || nm.front() == 'd' ) )
          nm.front() = 'H';
        hnames.insert( nm );
      }
    } else {
      r.others.insert( atom.to_string() );
    }
    res.labels.push_back( std::move( lbl ) );
  }

  std::size_t nWat = 0, nAA = 0;
  std::vector<std::string> unchecked;
  std::set<std::string> uncheckedSet;
  for ( auto& r : residues ) {
    if ( r.comp == "HOH" || r.comp == "DOD" ) {
      nWat += ( r.nH() < 2 ? 1 : 0 );
      continue;
    }
    auto itAA = std::find_if( std::begin( s_aminoAcids ),
                              std::end( s_aminoAcids ),
                              [&r]( const AminoAcid& a )
                              { return a.name == r.comp; } );
    if ( itAA != std::end( s_aminoAcids ) ) {
      const unsigned need = itAA->nCH + ( r.comp == "PRO" ? 0 : 1 );
      nAA += ( r.nH() < need ? 1 : 0 );
      continue;
    }
    if ( r.others.size() == 1 && r.hnames.empty() && r.althnames.empty() )
      continue;//(an ion)
    if ( uncheckedSet.insert( r.comp ).second )
      unchecked.push_back( r.comp );
  }
  std::vector<std::string> lacks;
  if ( nWat )
    lacks.push_back( count( nWat, "water molecule", "has", "have" )
                     + " fewer than two H or D atoms" );
  if ( nAA )
    lacks.push_back( count( nAA, "amino acid residue", "lacks", "lack" )
                     + " H or D atoms" );
  if ( nOcc0 )
    lacks.push_back( count( nOcc0, "atom", "has", "have" ) + " occupancy 0"
                     + ( nOcc0 == 1 ? " (its position was" : " (their positions"
                         " were" ) + " not determined)" );
  if ( !lacks.empty() )
    NCRYSTAL_THROW2( BadInput, "The macromolecular CIF data in " << where
                     << " lacks atoms: " << joinList( lacks ) << ". NCrystal"
                     " can not yet create materials from such data (please"
                     " share your file with NCrystal developers if you want"
                     " this)." );

  if ( !unchecked.empty() ) {
    constexpr std::size_t nmax = 10;
    std::vector<std::string> shown( unchecked.begin(),
                                    unchecked.begin()
                                    + ncmin( nmax, unchecked.size() ) );
    if ( unchecked.size() > nmax )
      shown.push_back( std::to_string( unchecked.size() - nmax )
                       + " others" );
    warnfct( "The macromolecular CIF data in " + where + " was not checked"
             " for missing H or D atoms in its residues of type"
             + ( unchecked.size() == 1 ? " " : "s " ) + joinList( shown )
             + "." );
  }
  if ( mm.anisoGiven )
    warnfct( "The macromolecular CIF data in " + where + " has anisotropic"
             " displacements (_atom_site_anisotrop), which are not supported"
             " and were ignored." );
  warnfct( "The macromolecular CIF data in " + where + " does not include the"
           " disordered (bulk) solvent of the crystal, which is therefore"
           " missing from the material." );
  return res;
}
