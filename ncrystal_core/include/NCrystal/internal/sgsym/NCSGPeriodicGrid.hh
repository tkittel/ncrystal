#ifndef NCrystal_SGPeriodicGrid_hh
#define NCrystal_SGPeriodicGrid_hh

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

#include "NCrystal/internal/utils/NCVector.hh"
#include "NCrystal/internal/utils/NCMath.hh"
#include "NCrystal/core/NCSmallVector.hh"

//Periodic grid of fractional positions, for finding positions near a point,
//and wrapping of fractional coordinates.

namespace NCRYSTAL_NAMESPACE {

  //Fractional coordinate wrapped into [0,1) (-0 becomes 0):
  inline double wrapFractCoord( double x )
  {
    double r = x - std::floor( x );
    if ( !( r < 1.0 ) )
      r = 0.0;//x-floor(x) can round to exactly 1.0
    return r == 0.0 ? 0.0 : r;
  }

  inline Vector wrapFractPos( const Vector& v )
  {
    return Vector( wrapFractCoord( v.x() ), wrapFractCoord( v.y() ),
                   wrapFractCoord( v.z() ) );
  }

  //Indices of positions wrapped into [0,1), binned into a periodic grid of
  //n[0]*n[1]*n[2] cells, for visiting the positions in the cell of a point
  //and in the neighbouring cells (each cell once). Any position within a
  //periodic coordinate difference of 1/n[i] along each axis i is visited:
  class PeriodicGrid final {
  public:
    PeriodicGrid( const std::vector<Vector>& wrapped,
                  std::array<unsigned,3> n )
      : m_n( n )
    {
#ifndef NDEBUG
      nc_assert_always( n[0] >= 1 && n[1] >= 1 && n[2] >= 1 );
      for ( auto& p : wrapped )
        for ( unsigned a = 0; a < 3; ++a )
          nc_assert_always( p[a] >= 0.0 && p[a] < 1.0 );
#endif
      m_start.assign( std::size_t(n[0]) * n[1] * n[2] + 1, 0 );
      std::vector<unsigned> cells;
      cells.reserve( wrapped.size() );
      for ( auto& p : wrapped ) {
        cells.push_back( cellOf( p ) );
        ++m_start[ cells.back() + 1 ];
      }
      for ( std::size_t i = 1; i < m_start.size(); ++i )
        m_start[i] += m_start[i-1];
      m_idx.resize( wrapped.size() );
      auto next = m_start;
      for ( std::size_t i = 0; i < cells.size(); ++i )
        m_idx[ next[ cells[i] ]++ ] = static_cast<unsigned>( i );
    }

    //Calls f(index) for the positions near the wrapped point p (those in
    //the cell of p first), until it returns true. Neighbouring cells are
    //only visited where p is within r (at most 1/n[i]) of their side, so
    //all positions within a periodic coordinate difference r along each
    //axis are visited (r=kInfinity for all neighbouring cells):
    template<class TFct>
    void visitNear( const Vector& p, double r, TFct&& f ) const
    {
      std::array<SmallVector<unsigned,3>,3> nb;
      for ( unsigned a = 0; a < 3; ++a ) {
        const unsigned n = m_n[a];
        const unsigned c = coord( p[a], n );
        nb[a].push_back( c );
        //(with a margin for rounding errors):
        const double rr = r + 1e-12;
        const bool up = ( n >= 2 && ( c + 1.0 ) / n - p[a] <= rr );
        const bool down = ( n >= 2 && p[a] - double( c ) / n <= rr );
        if ( n == 2 ) {
          if ( up || down )
            nb[a].push_back( 1 - c );
        } else {
          if ( up )
            nb[a].push_back( ( c + 1 ) % n );
          if ( down )
            nb[a].push_back( ( c + n - 1 ) % n );
        }
      }
      for ( auto i : nb[0] )
        for ( auto j : nb[1] )
          for ( auto k : nb[2] ) {
            const auto cell = ( i * m_n[1] + j ) * m_n[2] + k;
            for ( auto q = m_start[cell]; q < m_start[cell+1]; ++q )
              if ( f( m_idx[q] ) )
                return;
          }
    }

  private:
    std::array<unsigned,3> m_n;
    std::vector<unsigned> m_start;//cell begin offsets in m_idx
    std::vector<unsigned> m_idx;
    static unsigned coord( double x, unsigned n )
    {
      return ncmin( n - 1, static_cast<unsigned>( x * n ) );
    }
    unsigned cellOf( const Vector& p ) const
    {
      return ( coord( p.x(), m_n[0] ) * m_n[1]
               + coord( p.y(), m_n[1] ) ) * m_n[2] + coord( p.z(), m_n[2] );
    }
  };

  //Number of grid cells along an axis for n positions, so the cells are
  //at least width wide with a margin for rounding errors (and their total
  //number is at most about n/2):
  inline unsigned gridCells( std::size_t n, double width )
  {
    const double ncap = ncmax( 1.0, std::floor( std::cbrt( 0.5 * n ) ) );
    const double nmax = std::floor( 1.0 / ( 1.01 * width ) );
    return static_cast<unsigned>( ncclamp( nmax, 1.0, ncap ) );
  }

}

#endif
