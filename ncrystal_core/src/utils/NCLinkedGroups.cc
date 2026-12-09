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

#include "NCrystal/internal/utils/NCLinkedGroups.hh"
#include "NCrystal/internal/utils/NCMath.hh"

namespace NC = NCrystal;

namespace NCRYSTAL_NAMESPACE {
  namespace {

    using Idx = std::vector<std::size_t>;
    using Edges = std::vector<std::pair<std::size_t,std::size_t>>;
    constexpr auto none = std::numeric_limits<std::size_t>::max();

    //Linked items, with the links of a spanning tree of them:
    struct Comp {
      Idx items;
      Edges edges;
    };

    class UnionFind final {
      Idx m_p;
    public:
      UnionFind( std::size_t n ) : m_p( n )
      {
        for ( auto i : ncrange( n ) )
          vectAt( m_p, i ) = i;
      }
      std::size_t root( std::size_t k )
      {
        while ( vectAt( m_p, k ) != k )
          k = vectAt( m_p, k ) = vectAt( m_p, vectAt( m_p, k ) );
        return k;
      }
      //Joins the sets of x and y (the root of y is kept), false if already
      //joined:
      bool join( std::size_t x, std::size_t y )
      {
        x = root( x );
        y = root( y );
        if ( x == y )
          return false;
        vectAt( m_p, x ) = y;
        return true;
      }
    };

    //First position at or after p (p<=n) not skipped (n is never skipped):
    class Skip final {
      Idx m_nx;
    public:
      Skip( std::size_t n = 0 ) : m_nx( n + 1 )
      {
        for ( auto i : ncrange( n + 1 ) )
          vectAt( m_nx, i ) = i;
      }
      std::size_t get( std::size_t p )
      {
        while ( vectAt( m_nx, p ) != p )
          p = vectAt( m_nx, p ) = vectAt( m_nx, vectAt( m_nx, p ) );
        return p;
      }
      void skip( std::size_t p ) { vectAt( m_nx, p ) = p + 1; }
    };

    //Maximum of values over positions, with updates (-inf for none):
    class MaxTree final {
      std::size_t m_n = 1;
      VectD m_t;
      template<class F>
      void visit( std::size_t k, std::size_t a, std::size_t b,
                  std::size_t lo, std::size_t hi, double x, F& f ) const
      {
        if ( b <= lo || hi <= a || vectAt( m_t, k ) < x )
          return;
        if ( k >= m_n ) {
          f( k - m_n );
          return;
        }
        const auto c = ( a + b ) / 2;
        visit( 2 * k, a, c, lo, hi, x, f );
        visit( 2 * k + 1, c, b, lo, hi, x, f );
      }
    public:
      MaxTree() = default;
      MaxTree( const VectD& v )
      {
        while ( m_n < v.size() )
          m_n *= 2;
        m_t.assign( 2 * m_n, -kInfinity );
        std::copy( v.begin(), v.end(), m_t.begin() + m_n );
        for ( auto k = m_n; k-- > 1; )
          vectAt( m_t, k ) = ncmax( vectAt( m_t, 2*k ), vectAt( m_t, 2*k+1 ) );
      }
      void set( std::size_t p, double x )
      {
        p += m_n;
        vectAt( m_t, p ) = x;
        for ( p /= 2; p; p /= 2 )
          vectAt( m_t, p ) = ncmax( vectAt( m_t, 2*p ), vectAt( m_t, 2*p+1 ) );
      }
      double max() const { return vectAt( m_t, 1 ); }
      //Leftmost position of the maximum:
      std::size_t argmax() const
      {
        std::size_t k = 1;
        while ( k < m_n )
          k = ( vectAt( m_t, 2*k ) == vectAt( m_t, k ) ? 2 * k : 2 * k + 1 );
        return k - m_n;
      }
      //Over positions [lo,hi):
      double max( std::size_t lo, std::size_t hi ) const
      {
        double r = -kInfinity;
        for ( lo += m_n, hi += m_n; lo < hi; lo /= 2, hi /= 2 ) {
          if ( lo & 1 )
            r = ncmax( r, vectAt( m_t, lo++ ) );
          if ( hi & 1 )
            r = ncmax( r, vectAt( m_t, --hi ) );
        }
        return r;
      }
      //Calls f(p) for the positions p in [lo,hi) with values >= x:
      template<class F>
      void forEachAtLeast( std::size_t lo, std::size_t hi, double x,
                           F f ) const
      {
        visit( 1, 0, m_n, lo, hi, x, f );
      }
    };

    //Number of alive positions in [0,p) (Fenwick tree, all alive at first):
    class AliveCount final {
      Idx m_t;
      static std::size_t low( std::size_t i ) { return i & ( ~i + 1 ); }
    public:
      AliveCount( std::size_t n = 0 ) : m_t( n + 1, 1 )
      {
        vectAt( m_t, 0 ) = 0;
        for ( std::size_t i = 1; i <= n; ++i )
          if ( i + low( i ) <= n )
            vectAt( m_t, i + low( i ) ) += vectAt( m_t, i );
      }
      void kill( std::size_t p )
      {
        for ( ++p; p < m_t.size(); p += low( p ) )
          --vectAt( m_t, p );
      }
      std::size_t count( std::size_t p ) const
      {
        std::size_t r = 0;
        for ( ; p; p -= low( p ) )
          r += vectAt( m_t, p );
        return r;
      }
    };

    class LinkGrouper final {
      Span<const LinkVariable> m_vars;
    public:
      LinkGrouper( Span<const LinkVariable> v ) : m_vars( v ) {}
      Span<const LinkVariable> vars() const { return m_vars; }

      bool linked( std::size_t i, std::size_t j ) const
      {
        for ( auto& v : m_vars )
          if ( ncabs( v.values[i] - v.values[j] )
               > v.tol * ncmax( v.scales[i], v.scales[j] ) )
            return false;
        return true;
      }

      //Gap of neighbouring items a,b (sorted by value) of v (infinite if
      //their tolerance is 0):
      static double gap( const LinkVariable& v, std::size_t a, std::size_t b )
      {
        const double d = v.values[b] - v.values[a];
        const double w = v.tol * ncmax( v.scales[a], v.scales[b] );
        //Never dividing by 0, even if a compiler evaluates the division
        //before the condition (see SAB::safeLogOrElse):
        volatile double vw = ( w > 0.0 ? w : 1.0 );
        const double r = d / vw;
        return d > 0.0 ? ( w > 0.0 ? r : kInfinity ) : 0.0;
      }

      //Sorted by value, and equal values by scale (so the gaps, which use
      //the scales of the neighbours, do not depend on the order of g):
      static Idx sortedByValue( const LinkVariable& v, Idx g )
      {
        std::stable_sort( g.begin(), g.end(),
                          [&v]( std::size_t i, std::size_t j )
                          { return ( v.values[i] != v.values[j]
                                     ? v.values[i] < v.values[j]
                                     : v.scales[i] < v.scales[j] ); } );
        return g;
      }

      //Positions [lo,hi) of the sorted values vals within w of vals[k], by
      //the comparison of linked (monotone in the position, as rounded
      //subtraction is):
      static std::pair<std::size_t,std::size_t>
      reach( const VectD& vals, std::size_t k, double w )
      {
        const double x = vectAt( vals, k );
        auto b = vals.begin();
        auto lo = std::partition_point( b, b + k, [x,w]( double y )
                                        { return ncabs( x - y ) > w; } );
        auto hi = std::partition_point( b + k + 1, vals.end(),
                                        [x,w]( double y )
                                        { return ncabs( y - x ) <= w; } );
        return { std::size_t( lo - b ), std::size_t( hi - b ) };
      }

      //Splits g into the parts not linked to each other in v alone (so not
      //in all variables either). Sorted by v, each item is linked in v with
      //all items in its reach, so the parts are runs of positions not joined
      //by any reach:
      static std::vector<Idx> split1D( const LinkVariable& v, const Idx& g )
      {
        const auto sg = sortedByValue( v, g );
        const std::size_t m = sg.size();
        VectD vals;
        vals.reserve( m );
        for ( auto i : sg )
          vals.push_back( v.values[i] );
        //Changes of the number of reaches joining positions p and p+1:
        std::vector<std::ptrdiff_t> d( m, 0 );
        for ( auto k : ncrange( m ) ) {
          const auto r = reach( vals, k, v.tol * v.scales[vectAt( sg, k )] );
          if ( r.second - r.first > 1 ) {
            ++vectAt( d, r.first );
            --vectAt( d, r.second - 1 );
          }
        }
        std::vector<Idx> res( 1 );
        std::ptrdiff_t njoin = 0;
        for ( auto p : ncrange( m ) ) {
          res.back().push_back( vectAt( sg, p ) );
          njoin += vectAt( d, p );
          if ( njoin == 0 && p + 1 < m )
            res.emplace_back();
        }
        return res;
      }

      //Minimum and maximum of values over ranges of positions (sparse
      //table):
      class RangeMinMax final {
        std::vector<VectD> m_min, m_max;
      public:
        RangeMinMax( VectD v )
        {
          const std::size_t n = v.size();
          m_min.push_back( v );
          m_max.push_back( std::move( v ) );
          for ( std::size_t h = 1; 2 * h <= n; h *= 2 ) {
            const auto& a = m_min.back();
            const auto& b = m_max.back();
            VectD mn( n + 1 - 2 * h ), mx( n + 1 - 2 * h );
            for ( std::size_t i = 0; i < mn.size(); ++i ) {
              vectAt( mn, i ) = ncmin( vectAt( a, i ), vectAt( a, i+h ) );
              vectAt( mx, i ) = ncmax( vectAt( b, i ), vectAt( b, i+h ) );
            }
            m_min.push_back( std::move( mn ) );
            m_max.push_back( std::move( mx ) );
          }
        }
        //Over positions [lo,hi), hi>lo:
        PairDD get( std::size_t lo, std::size_t hi ) const
        {
          nc_assert( hi > lo );
          std::size_t j = 0;
          while ( ( std::size_t(2) << j ) <= hi - lo )
            ++j;
          const std::size_t h = std::size_t(1) << j;
          const auto& mn = vectAt( m_min, j );
          const auto& mx = vectAt( m_max, j );
          return { ncmin( vectAt( mn, lo ), vectAt( mn, hi-h ) ),
                   ncmax( vectAt( mx, lo ), vectAt( mx, hi-h ) ) };
        }
      };

      //Connected components of the linked items of g, comparing each item
      //only with those in its reach in the variable with the fewest such
      //pairs (each linked pair is found from its item of larger scale). If
      //the whole reach of an item is within its tolerance in the other
      //variables too, it is joined at once:
      void linkedComponents( Idx g, std::vector<Comp>& res ) const
      {
        if ( g.size() < 2 || m_vars.empty() ) {
          res.push_back( { std::move( g ), {} } );
          return;
        }
        using Range = std::pair<std::size_t,std::size_t>;
        const LinkVariable* bestv = nullptr;
        Idx best;
        std::vector<Range> bestRanges;
        std::size_t bestPairs = 0;
        for ( auto& v : m_vars ) {
          auto sg = sortedByValue( v, g );
          VectD vals;
          vals.reserve( sg.size() );
          for ( auto i : sg )
            vals.push_back( v.values[i] );
          std::vector<Range> ranges;
          ranges.reserve( sg.size() );
          std::size_t npairs = 0;
          for ( auto k : ncrange( sg.size() ) ) {
            ranges.push_back( reach( vals, k,
                                     v.tol * v.scales[vectAt( sg, k )] ) );
            npairs += ranges.back().second - ranges.back().first;
          }
          if ( !bestv || npairs < bestPairs ) {
            bestv = &v;
            best = std::move( sg );
            bestRanges = std::move( ranges );
            bestPairs = npairs;
          }
        }
        const std::size_t m = best.size();
        std::vector<const LinkVariable*> others;
        std::vector<RangeMinMax> tables;
        for ( auto& v : m_vars ) {
          if ( &v == bestv )
            continue;
          VectD vals;
          vals.reserve( m );
          for ( auto i : best )
            vals.push_back( v.values[i] );
          others.push_back( &v );
          tables.emplace_back( std::move( vals ) );
        }
        //Linked sets of positions in best, the links joining them, and the
        //next position p at or after each whose link to p+1 was not yet made
        //by a joined reach:
        UnionFind uf( m );
        Edges edges;
        Skip open( m );
        auto join = [&uf,&edges]( std::size_t x, std::size_t y )
        {
          if ( uf.join( x, y ) )
            edges.emplace_back( x, y );
        };
        for ( auto a : ncrange( m ) ) {
          const auto& r = vectAt( bestRanges, a );
          bool all = true;
          for ( auto j : ncrange( others.size() ) ) {
            const auto& v = *vectAt( others, j );
            const double x = v.values[vectAt( best, a )];
            const double w = v.tol * v.scales[vectAt( best, a )];
            const auto mm = vectAt( tables, j ).get( r.first, r.second );
            if ( ncabs( x - mm.first ) > w || ncabs( mm.second - x ) > w ) {
              all = false;
              break;
            }
          }
          if ( all ) {
            for ( auto p = open.get( r.first ); p + 1 < r.second;
                  p = open.get( p ) ) {
              if ( linked( vectAt( best, p ), vectAt( best, p+1 ) ) ) {
                join( p, p + 1 );//keeps the tree path-like
              } else {
                join( a, p );
                join( a, p + 1 );
              }
              open.skip( p );
            }
            continue;
          }
          for ( auto b = r.first; b < r.second; ++b )
            if ( uf.root( a ) != uf.root( b )
                 && linked( vectAt( best, a ), vectAt( best, b ) ) )
              join( a, b );
        }
        Idx ires( m, none );
        for ( auto k : ncrange( m ) ) {
          auto& i = vectAt( ires, uf.root( k ) );
          if ( i == none ) {
            i = res.size();
            res.emplace_back();
          }
          vectAt( res, i ).items.push_back( vectAt( best, k ) );
        }
        for ( auto& e : edges )
          vectAt( res, vectAt( ires, uf.root( e.first ) ) )
            .edges.emplace_back( vectAt( best, e.first ),
                                 vectAt( best, e.second ) );
      }

      //Connected components of the linked items of g. First g is split
      //into the parts not linked in a single variable (cheap), until no
      //variable splits a part, so that only those parts need the comparison
      //of items in linkedComponents:
      std::vector<Comp> components( Idx g ) const
      {
        std::vector<Comp> res;
        std::vector<Idx> todo;
        todo.push_back( std::move( g ) );
        while ( !todo.empty() ) {
          Idx cur = std::move( todo.back() );
          todo.pop_back();
          bool split = false;
          for ( auto& v : m_vars ) {
            if ( cur.size() < 2 )
              break;
            auto parts = split1D( v, cur );
            if ( parts.size() > 1 ) {
              for ( auto& p : parts )
                todo.push_back( std::move( p ) );
              split = true;
              break;
            }
          }
          if ( !split )
            linkedComponents( std::move( cur ), res );
        }
        return res;
      }

      //Whether all pairs of sg (sorted by the values of v) agree in v. If
      //not, w is set to the positions of a disagreeing pair:
      static bool agrees( const LinkVariable& v, const Idx& sg,
                          std::pair<std::size_t,std::size_t>& w )
      {
        const std::size_t n = sg.size();
        const auto lo = sg.front();
        const auto hi = sg.back();
        const double d = v.values[hi] - v.values[lo];
        w = { 0, n - 1 };
        if ( d > v.tol * ncmax( v.scales[lo], v.scales[hi] ) )
          return false;
        double smin = v.scales[lo];
        for ( auto i : sg )
          smin = ncmin( smin, v.scales[i] );
        if ( d <= v.tol * smin )
          return true;
        //A pair k<j disagrees if j is above the tolerance of k, so at or
        //after the end p[k] of the reach of k, and k is below the tolerance
        //of j, so before the start q of the reach of j. So look for a j
        //with the smallest p[k] of the k before q at or before j:
        VectD vals( n );
        for ( auto k : ncrange( n ) )
          vectAt( vals, k ) = v.values[vectAt( sg, k )];
        Idx minp( n ), mink( n );//smallest p[k] of k<=i, and that k
        for ( auto k : ncrange( n ) ) {
          const auto p
            = reach( vals, k, v.tol * v.scales[vectAt( sg, k )] ).second;
          const bool here = ( k == 0 || p < vectAt( minp, k-1 ) );
          vectAt( minp, k ) = ( here ? p : vectAt( minp, k-1 ) );
          vectAt( mink, k ) = ( here ? k : vectAt( mink, k-1 ) );
        }
        for ( auto j : ncrange( n ) ) {
          const auto q
            = reach( vals, j, v.tol * v.scales[vectAt( sg, j )] ).first;
          if ( q > 0 && vectAt( minp, q-1 ) <= j ) {
            w = { vectAt( mink, q-1 ), j };
            return false;
          }
        }
        return true;
      }

    };

    //Linked items, from which items are removed, keeping track of the
    //sorted values of each variable (with the gaps of neighbours and whether
    //all agree), and of a spanning tree of links of the rest, to find
    //whether it is still linked (searching for new links only from the
    //parts of the tree not containing its largest part). Items are referred
    //to by local indices:
    class Group final {
      const LinkGrouper& m_lg;
      Span<const LinkVariable> m_vars;
      Idx m_items;//global index of local items
      std::vector<char> m_alive;
      std::size_t m_nalive;
      struct Var {
        Idx pos, at;//position of local item, and local item at position
        VectD vals;//at positions
        Skip next, prev;//alive positions at or after p (prev: mirrored)
        MaxTree gaps;//to the previous alive item, -1 if none
        MaxTree negScales;
        bool agrees = false;
        std::pair<std::size_t,std::size_t> witness = { none, none };
        MaxTree umax, unegmin;//values at the positions in m_u (not for m_u)
      };
      std::vector<Var> m_v;
      std::size_t m_u = 0;//variable in which to search for links
      MaxTree m_rightEdges, m_negLeftEdges;//of the ranges of linked values
      AliveCount m_ucount;
      std::vector<Idx> m_adj;//links of the tree (also to removed items)
      Idx m_mark, m_sid, m_pid;
      std::size_t m_stamp = 0;

      std::size_t prevAlive( Var& x, std::size_t p )
      {
        const auto n = m_items.size();
        const auto q = x.prev.get( n - 1 - p );
        return q < n ? n - 1 - q : none;
      }

      void updateGap( std::size_t vi, std::size_t q )
      {
        auto& x = vectAt( m_v, vi );
        const auto p = ( q ? prevAlive( x, q - 1 ) : none );
        auto item = [&x,this]( std::size_t r )
                    { return vectAt( m_items, vectAt( x.at, r ) ); };
        x.gaps.set( q, ( p == none ? -1.0
                         : LinkGrouper::gap( m_vars[vi], item( p ),
                                             item( q ) ) ) );
      }

      void remove( std::size_t l )
      {
        nc_assert( vectAt( m_alive, l ) );
        vectAt( m_alive, l ) = 0;
        --m_nalive;
        const auto n = m_items.size();
        const auto pu = vectAt( vectAt( m_v, m_u ).pos, l );
        for ( auto vi : ncrange( m_v.size() ) ) {
          auto& x = vectAt( m_v, vi );
          const auto p = vectAt( x.pos, l );
          x.next.skip( p );
          x.prev.skip( n - 1 - p );
          x.gaps.set( p, -1.0 );
          x.negScales.set( p, -kInfinity );
          const auto q = x.next.get( p );
          if ( q < n )
            updateGap( vi, q );
          if ( vi != m_u ) {
            x.umax.set( pu, -kInfinity );
            x.unegmin.set( pu, -kInfinity );
          }
        }
        m_rightEdges.set( pu, -kInfinity );
        m_negLeftEdges.set( pu, -kInfinity );
        m_ucount.kill( pu );
      }

      //LinkGrouper::agrees for the alive items, its last check only if no
      //disagreeing pair found by it earlier is left:
      bool agrees( std::size_t vi )
      {
        auto& x = vectAt( m_v, vi );
        if ( x.agrees )
          return true;
        const auto& v = m_vars[vi];
        const auto n = m_items.size();
        const auto lo = vectAt( m_items, vectAt( x.at, x.next.get( 0 ) ) );
        const auto hi
          = vectAt( m_items, vectAt( x.at, prevAlive( x, n - 1 ) ) );
        const double d = v.values[hi] - v.values[lo];
        if ( d > v.tol * ncmax( v.scales[lo], v.scales[hi] ) )
          return false;
        if ( d <= v.tol * -x.negScales.max() )
          return x.agrees = true;
        const auto& w = x.witness;
        if ( w.first != none && vectAt( m_alive, w.first )
             && vectAt( m_alive, w.second ) )
          return false;
        Idx sl, sg;
        for ( auto p = x.next.get( 0 ); p < n; p = x.next.get( p + 1 ) ) {
          sl.push_back( vectAt( x.at, p ) );
          sg.push_back( vectAt( m_items, vectAt( x.at, p ) ) );
        }
        std::pair<std::size_t,std::size_t> wp;
        if ( LinkGrouper::agrees( v, sg, wp ) )
          return x.agrees = true;
        x.witness = { vectAt( sl, wp.first ), vectAt( sl, wp.second ) };
        return false;
      }

      //Parts of the tree of the alive items, after removing the items ls,
      //apart from one (the largest, or the only one not searched through):
      std::vector<Idx> treeParts( const Idx& ls )
      {
        ++m_stamp;
        Idx starts;
        for ( auto l : ls )
          for ( auto b : vectAt( m_adj, l ) )
            if ( vectAt( m_alive, b ) && vectAt( m_mark, b ) != m_stamp ) {
              vectAt( m_mark, b ) = m_stamp;
              starts.push_back( b );
            }
        const auto k = starts.size();
        if ( k < 2 )
          return {};
        //Searches from each start in turn, joining searches which meet:
        ++m_stamp;
        std::vector<Idx> seen( k );
        Idx head( k, 0 ), pend( k, 1 );
        UnionFind uf( k );
        for ( auto i : ncrange( k ) ) {
          vectAt( m_mark, vectAt( starts, i ) ) = m_stamp;
          vectAt( m_sid, vectAt( starts, i ) ) = i;
          vectAt( seen, i ).push_back( vectAt( starts, i ) );
        }
        std::size_t nactive = k;
        while ( nactive > 1 ) {
          for ( auto i : ncrange( k ) ) {
            if ( vectAt( head, i ) == vectAt( seen, i ).size() )
              continue;
            const auto c = vectAt( vectAt( seen, i ), vectAt( head, i )++ );
            for ( auto b : vectAt( m_adj, c ) ) {
              if ( !vectAt( m_alive, b ) )
                continue;
              if ( vectAt( m_mark, b ) != m_stamp ) {
                vectAt( m_mark, b ) = m_stamp;
                vectAt( m_sid, b ) = i;
                vectAt( seen, i ).push_back( b );
                ++vectAt( pend, uf.root( i ) );
                continue;
              }
              const auto r1 = uf.root( i );
              const auto r2 = uf.root( vectAt( m_sid, b ) );
              if ( r1 != r2 ) {
                nactive -= ( vectAt( pend, r2 ) > 0 ? 1 : 0 );
                vectAt( pend, r1 ) += vectAt( pend, r2 );
                uf.join( r2, r1 );
              }
            }
            if ( --vectAt( pend, uf.root( i ) ) == 0 )
              --nactive;
            if ( nactive < 2 )
              break;
          }
        }
        std::vector<Idx> parts( k );
        for ( auto i : ncrange( k ) ) {
          auto& t = vectAt( parts, uf.root( i ) );
          const auto& si = vectAt( seen, i );
          t.insert( t.end(), si.begin(), si.end() );
        }
        std::size_t rest = none;
        for ( auto i : ncrange( k ) )
          if ( uf.root( i ) == i
               && ( rest == none
                    || ( vectAt( pend, i ) > 0 ) > ( vectAt( pend, rest ) > 0 )
                    || ( ( vectAt( pend, i ) > 0 )
                         == ( vectAt( pend, rest ) > 0 )
                         && ( vectAt( parts, i ).size()
                              > vectAt( parts, rest ).size() ) ) ) )
            rest = i;
        std::vector<Idx> res;
        for ( auto i : ncrange( k ) )
          if ( uf.root( i ) == i && i != rest )
            res.push_back( std::move( vectAt( parts, i ) ) );
        return res;
      }

      //Links the parts (from treeParts) to each other and to the rest,
      //adding the links to the tree, and returns the items not linked to
      //the rest, as linked groups:
      std::vector<Idx> reconnect( const std::vector<Idx>& parts )
      {
        const std::size_t m = parts.size();//the rest is part m
        const auto n = m_items.size();
        auto& xu = vectAt( m_v, m_u );
        const auto& vu = m_vars[m_u];
        Idx sp;//positions in m_u of the items of the parts
        for ( auto j : ncrange( m ) )
          for ( auto l : vectAt( parts, j ) ) {
            vectAt( m_pid, l ) = j;
            sp.push_back( vectAt( xu.pos, l ) );
          }
        std::sort( sp.begin(), sp.end() );
        UnionFind uf( m + 1 );
        Skip open( sp.size() );
        auto part = [this,m]( std::size_t l )
        { return vectAt( m_pid, l ) == none ? m : vectAt( m_pid, l ); };
        auto joined = [&]( std::size_t a, std::size_t b )
        { return uf.root( part( a ) ) == uf.root( part( b ) ); };
        auto join = [&]( std::size_t a, std::size_t b )
        {
          if ( uf.join( part( a ), part( b ) ) ) {
            vectAt( m_adj, a ).push_back( b );
            vectAt( m_adj, b ).push_back( a );
          }
        };
        auto joinedRest = [&]( std::size_t a )
        { return uf.root( part( a ) ) == uf.root( m ); };
        for ( auto& pa : parts ) {
          for ( auto a : pa ) {
            //As in linkedComponents, but only the links to other parts:
            const auto ia = vectAt( m_items, a );
            const auto r = LinkGrouper::reach( xu.vals, vectAt( xu.pos, a ),
                                               vu.tol * vu.scales[ia] );
            bool all = true;
            for ( auto vi : ncrange( m_v.size() ) ) {
              if ( vi == m_u )
                continue;
              const auto& v = m_vars[vi];
              const double x = v.values[ia];
              const double w = v.tol * v.scales[ia];
              const double mx = vectAt( m_v, vi ).umax.max( r.first, r.second );
              const double mn
                = -vectAt( m_v, vi ).unegmin.max( r.first, r.second );
              if ( ncabs( x - mn ) > w || ncabs( mx - x ) > w ) {
                all = false;
                break;
              }
            }
            if ( all ) {
              const std::size_t i0 = ( std::lower_bound( sp.begin(), sp.end(),
                                                         r.first )
                                       - sp.begin() );
              const std::size_t i1 = ( std::lower_bound( sp.begin(), sp.end(),
                                                         r.second )
                                       - sp.begin() );
              for ( auto i = open.get( i0 ); i + 1 < i1; i = open.get( i ) ) {
                const auto b = vectAt( xu.at, vectAt( sp, i ) );
                const auto c = vectAt( xu.at, vectAt( sp, i+1 ) );
                if ( m_lg.linked( vectAt( m_items, b ),
                                  vectAt( m_items, c ) ) ) {
                  join( b, c );
                } else {
                  join( a, b );
                  join( a, c );
                }
                open.skip( i );
              }
              if ( !joinedRest( a )
                   && ( m_ucount.count( r.second ) - m_ucount.count( r.first )
                        > i1 - i0 ) ) {
                auto p = xu.next.get( r.first );
                while ( vectAt( m_pid, vectAt( xu.at, p ) ) != none )
                  p = xu.next.get( p + 1 );
                join( a, vectAt( xu.at, p ) );
              }
            } else {
              for ( auto p = xu.next.get( r.first ); p < r.second;
                    p = xu.next.get( p + 1 ) ) {
                const auto b = vectAt( xu.at, p );
                if ( !joined( a, b )
                     && m_lg.linked( ia, vectAt( m_items, b ) ) )
                  join( a, b );
              }
            }
            //Links found from the other side, outside the reach of a (those
            //with other parts are found from them):
            if ( joinedRest( a ) )
              continue;
            auto f = [&]( std::size_t p )
            {
              const auto b = vectAt( xu.at, p );
              if ( vectAt( m_pid, b ) == none && !joinedRest( a )
                   && m_lg.linked( ia, vectAt( m_items, b ) ) )
                join( a, b );
            };
            const double x = vectAt( xu.vals, vectAt( xu.pos, a ) );
            m_rightEdges.forEachAtLeast( 0, r.first, x, f );
            m_negLeftEdges.forEachAtLeast( r.second, n, -x, f );
          }
        }
        std::vector<Idx> res;
        Idx ires( m + 1, none );
        const auto rr = uf.root( m );
        for ( auto j : ncrange( m ) ) {
          const auto rj = uf.root( j );
          if ( rj != rr ) {
            if ( vectAt( ires, rj ) == none ) {
              vectAt( ires, rj ) = res.size();
              res.emplace_back();
            }
            auto& t = vectAt( res, vectAt( ires, rj ) );
            const auto& pj = vectAt( parts, j );
            t.insert( t.end(), pj.begin(), pj.end() );
          }
          for ( auto l : vectAt( parts, j ) )
            vectAt( m_pid, l ) = none;
        }
        return res;
      }

    public:

      //From linked items, with the links of a spanning tree of them. The
      //vector loc is for the local indices of all items:
      Group( const LinkGrouper& lg, Comp c, Idx& loc )
        : m_lg( lg ),
          m_vars( lg.vars() ),
          m_items( std::move( c.items ) ),
          m_alive( m_items.size(), 1 ),
          m_nalive( m_items.size() ),
          m_v( m_vars.size() )
      {
        const auto n = m_items.size();
        nc_assert( n >= 2 && !m_v.empty() );
        for ( auto l : ncrange( n ) )
          vectAt( loc, vectAt( m_items, l ) ) = l;
        m_adj.resize( n );
        for ( auto& e : c.edges ) {
          const auto a = vectAt( loc, e.first );
          const auto b = vectAt( loc, e.second );
          vectAt( m_adj, a ).push_back( b );
          vectAt( m_adj, b ).push_back( a );
        }
        //Variable with the fewest pairs in reach (as in linkedComponents):
        std::size_t bestPairs = none;
        for ( auto vi : ncrange( m_v.size() ) ) {
          auto& x = vectAt( m_v, vi );
          const auto& v = m_vars[vi];
          const auto sg = LinkGrouper::sortedByValue( v, m_items );
          x.pos.resize( n );
          x.at.resize( n );
          x.vals.resize( n );
          VectD gaps( n ), negs( n );
          for ( auto p : ncrange( n ) ) {
            const auto l = vectAt( loc, vectAt( sg, p ) );
            vectAt( x.at, p ) = l;
            vectAt( x.pos, l ) = p;
            vectAt( x.vals, p ) = v.values[vectAt( sg, p )];
            vectAt( negs, p ) = -v.scales[vectAt( sg, p )];
            vectAt( gaps, p )
              = ( p ? LinkGrouper::gap( v, vectAt( sg, p-1 ), vectAt( sg, p ) )
                  : -1.0 );
          }
          x.next = Skip( n );
          x.prev = Skip( n );
          x.gaps = MaxTree( gaps );
          x.negScales = MaxTree( negs );
          std::size_t npairs = 0;
          for ( auto p : ncrange( n ) ) {
            const auto r
              = LinkGrouper::reach( x.vals, p,
                                    v.tol * v.scales[vectAt( sg, p )] );
            npairs += r.second - r.first;
          }
          if ( npairs < bestPairs ) {
            bestPairs = npairs;
            m_u = vi;
          }
        }
        const auto& xu = vectAt( m_v, m_u );
        const auto& vu = m_vars[m_u];
        VectD re( n ), nle( n );
        for ( auto p : ncrange( n ) ) {
          const double x = vectAt( xu.vals, p );
          const double w
            = vu.tol * vu.scales[vectAt( m_items, vectAt( xu.at, p ) )];
          //Wider by more than rounding errors, as checked with linked:
          const double e = w + 1e-12 * ( ncabs( x ) + w );
          vectAt( re, p ) = x + e;
          vectAt( nle, p ) = -( x - e );
        }
        m_rightEdges = MaxTree( re );
        m_negLeftEdges = MaxTree( nle );
        for ( auto vi : ncrange( m_v.size() ) ) {
          if ( vi == m_u )
            continue;
          VectD mx( n ), nmn( n );
          for ( auto p : ncrange( n ) ) {
            vectAt( mx, p )
              = m_vars[vi].values[vectAt( m_items, vectAt( xu.at, p ) )];
            vectAt( nmn, p ) = -vectAt( mx, p );
          }
          vectAt( m_v, vi ).umax = MaxTree( mx );
          vectAt( m_v, vi ).unegmin = MaxTree( nmn );
        }
        m_ucount = AliveCount( n );
        m_mark.assign( n, 0 );
        m_sid.assign( n, 0 );
        m_pid.assign( n, none );
      }

      //Splits off items at the largest gaps (as in linkedGroups), adding
      //the linked groups of the items split off to pending, until all
      //agree, then adds the rest to done:
      void run( std::vector<Comp>& pending, std::vector<Idx>& done )
      {
        const auto n = m_items.size();
        while ( true ) {
          double bestgap = -1.0;
          std::size_t bv = none;
          for ( auto vi : ncrange( m_v.size() ) ) {
            if ( m_nalive < 2 )
              break;
            if ( agrees( vi ) )
              continue;
            const double g = vectAt( m_v, vi ).gaps.max();
            if ( g > bestgap ) {
              bestgap = g;
              bv = vi;
            }
          }
          if ( bv == none ) {
            done.emplace_back();
            for ( auto l : ncrange( n ) )
              if ( vectAt( m_alive, l ) )
                done.back().push_back( vectAt( m_items, l ) );
            return;
          }
          //Items on the smaller side of the gap:
          auto& x = vectAt( m_v, bv );
          const auto bp = x.gaps.argmax();
          Idx lside, rside;
          const Idx* small = nullptr;
          for ( auto pl = x.next.get( 0 ), pr = bp; ; ) {
            if ( pl >= bp ) {
              small = &lside;
              break;
            }
            lside.push_back( vectAt( x.at, pl ) );
            pl = x.next.get( pl + 1 );
            if ( pr >= n ) {
              small = &rside;
              break;
            }
            rside.push_back( vectAt( x.at, pr ) );
            pr = x.next.get( pr + 1 );
          }
          std::vector<Idx> todo;
          todo.push_back( *small );
          while ( !todo.empty() ) {
            auto ls = std::move( todo.back() );
            todo.pop_back();
            Idx g;
            for ( auto l : ls ) {
              remove( l );
              g.push_back( vectAt( m_items, l ) );
            }
            for ( auto& c : m_lg.components( std::move( g ) ) )
              pending.push_back( std::move( c ) );
            auto parts = treeParts( ls );
            if ( !parts.empty() )
              for ( auto& t : reconnect( parts ) )
                todo.push_back( std::move( t ) );
          }
        }
      }
    };
  }
}

std::vector<std::size_t>
NC::linkedGroups( Span<const std::size_t> cls, Span<const LinkVariable> vars )
{
  const std::size_t n = cls.size();
#ifndef NDEBUG
  for ( auto& v : vars ) {
    nc_assert_always( v.values.size() == n && v.scales.size() == n );
    nc_assert_always( v.tol >= 0.0 );
  }
#endif
  LinkGrouper grouper( vars );
  //Items with equal class, values and scales (always in one group) are
  //entries, represented by one of them:
  auto cmp = [&cls,&vars]( std::size_t i, std::size_t j )
  {
    if ( cls[i] != cls[j] )
      return cls[i] < cls[j] ? -1 : 1;
    for ( auto& v : vars ) {
      if ( v.values[i] != v.values[j] )
        return v.values[i] < v.values[j] ? -1 : 1;
      if ( v.scales[i] != v.scales[j] )
        return v.scales[i] < v.scales[j] ? -1 : 1;
    }
    return 0;
  };
  Idx order( n );
  for ( auto i : ncrange( n ) )
    vectAt( order, i ) = i;
  std::sort( order.begin(), order.end(),
             [&cmp]( std::size_t i, std::size_t j )
             { return cmp( i, j ) < 0; } );
  Idx repr( n );//entry of each item
  std::vector<Idx> todo;//entries of each class
  for ( auto k : ncrange( n ) ) {
    const auto i = vectAt( order, k );
    const auto prev = ( k ? vectAt( order, k-1 ) : i );
    if ( k && cmp( prev, i ) == 0 ) {
      vectAt( repr, i ) = vectAt( repr, prev );
      continue;
    }
    vectAt( repr, i ) = i;
    if ( !k || cls[prev] != cls[i] )
      todo.emplace_back();
    todo.back().push_back( i );
  }
  //Groups of entries:
  std::vector<Comp> pending;
  for ( auto& t : todo )
    for ( auto& c : grouper.components( std::move( t ) ) )
      pending.push_back( std::move( c ) );
  std::vector<Idx> done;
  Idx loc( n );
  while ( !pending.empty() ) {
    auto c = std::move( pending.back() );
    pending.pop_back();
    if ( c.items.size() < 2 || vars.empty() ) {
      done.push_back( std::move( c.items ) );
      continue;
    }
    Group( grouper, std::move( c ), loc ).run( pending, done );
  }
  //Number the groups by smallest item:
  Idx group( n, none );
  for ( auto k : ncrange( done.size() ) )
    for ( auto i : vectAt( done, k ) )
      vectAt( group, i ) = k;
  Idx renum( done.size(), none );
  std::size_t next = 0;
  std::vector<std::size_t> res( n );
  for ( auto i : ncrange( n ) ) {
    auto& r = vectAt( renum, vectAt( group, vectAt( repr, i ) ) );
    if ( r == none )
      r = next++;
    vectAt( res, i ) = r;
  }
  return res;
}
