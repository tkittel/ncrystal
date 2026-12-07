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

    class LinkGrouper final {
      Span<const LinkVariable> m_vars;
    public:
      LinkGrouper( Span<const LinkVariable> v ) : m_vars( v ) {}

      bool linked( std::size_t i, std::size_t j ) const
      {
        for ( auto& v : m_vars )
          if ( ncabs( v.values[i] - v.values[j] )
               > v.tol * ncmax( v.scales[i], v.scales[j] ) )
            return false;
        return true;
      }

      static Idx sortedByValue( const LinkVariable& v, Idx g )
      {
        std::stable_sort( g.begin(), g.end(),
                          [&v]( std::size_t i, std::size_t j )
                          { return v.values[i] < v.values[j]; } );
        return g;
      }

      //Connected components of the linked items of g, comparing each item
      //only with those within its own tolerance (tol*scale) in the variable
      //with the fewest such pairs (each linked pair is found from its item of
      //larger scale):
      std::vector<Idx> components( Idx g ) const
      {
        std::vector<Idx> res;
        if ( g.size() < 2 || m_vars.empty() ) {
          res.push_back( std::move( g ) );
          return res;
        }
        using Range = std::pair<std::size_t,std::size_t>;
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
            const double w = v.tol * v.scales[sg[k]];
            auto lo = std::lower_bound( vals.begin(), vals.end(),
                                        vals[k] - w );
            auto hi = std::upper_bound( vals.begin(), vals.end(),
                                        vals[k] + w );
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
        Idx parent( best.size() );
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
            if ( ra != rb && linked( best[a], best[b] ) )
              parent[ra] = rb;
          }
        }
        std::map<std::size_t,Idx> comps;
        for ( auto k : ncrange( best.size() ) )
          comps[root( k )].push_back( best[k] );
        for ( auto& e : comps )
          res.push_back( std::move( e.second ) );
        return res;
      }

      //Whether all pairs of sg (sorted by the values of v) agree in v:
      static bool agrees( const LinkVariable& v, const Idx& sg )
      {
        const std::size_t n = sg.size();
        const auto lo = sg.front();
        const auto hi = sg.back();
        const double d = v.values[hi] - v.values[lo];
        if ( d > v.tol * ncmax( v.scales[lo], v.scales[hi] ) )
          return false;
        double smin = v.scales[lo];
        for ( auto i : sg )
          smin = ncmin( smin, v.scales[i] );
        if ( d <= v.tol * smin )
          return true;
        //A pair a<b disagrees if b is above the tolerance of a and a is
        //below the tolerance of b, so look at the largest lower edge
        //(value-tol*scale) of the items above the tolerance of each a:
        VectD vals( n ), maxEdge( n );
        for ( auto k : ncrange( n ) )
          vals[k] = v.values[sg[k]];
        for ( std::size_t k = n; k-- > 0; ) {
          const double edge = vals[k] - v.tol * v.scales[sg[k]];
          maxEdge[k] = ( k + 1 < n ? ncmax( edge, maxEdge[k+1] ) : edge );
        }
        for ( auto k : ncrange( n ) ) {
          const double w = v.tol * v.scales[sg[k]];
          const std::size_t p = std::upper_bound( vals.begin(), vals.end(),
                                                  vals[k] + w ) - vals.begin();
          if ( p < n && maxEdge[p] > vals[k] )
            return false;
        }
        return true;
      }

      //Largest gap of group g among the variables in which not all items
      //agree, as g sorted by that variable and the position of the gap in it
      //(empty if they agree in all variables):
      std::pair<Idx,std::size_t> largestGap( const Idx& g ) const
      {
        double bestgap = -1.0;
        std::pair<Idx,std::size_t> best;
        for ( auto& v : m_vars ) {
          auto sg = sortedByValue( v, g );
          if ( agrees( v, sg ) )
            continue;
          for ( std::size_t k = 1; k < sg.size(); ++k ) {
            const auto a = sg[k-1];
            const auto b = sg[k];
            const double d = v.values[b] - v.values[a];
            const double gap = ( d > 0.0
                                 ? d / ( v.tol * ncmax( v.scales[a],
                                                        v.scales[b] ) )
                                 : 0.0 );
            if ( gap > bestgap ) {
              bestgap = gap;
              best.second = k;
              best.first = ( k + 1 < sg.size() ? sg : std::move( sg ) );
            }
          }
        }
        return best;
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
    order[i] = i;
  std::sort( order.begin(), order.end(),
             [&cmp]( std::size_t i, std::size_t j )
             { return cmp( i, j ) < 0; } );
  Idx repr( n );//entry of each item
  std::vector<Idx> todo;//entries of each class
  for ( auto k : ncrange( n ) ) {
    const auto i = order[k];
    const auto prev = ( k ? order[k-1] : i );
    if ( k && cmp( prev, i ) == 0 ) {
      repr[i] = repr[prev];
      continue;
    }
    repr[i] = i;
    if ( !k || cls[prev] != cls[i] )
      todo.emplace_back();
    todo.back().push_back( i );
  }
  //Group of each entry:
  constexpr auto none = std::numeric_limits<std::size_t>::max();
  Idx group( n, none );
  std::size_t ngroups = 0;
  while ( !todo.empty() ) {
    auto cur = std::move( todo.back() );
    todo.pop_back();
    for ( auto& g : grouper.components( std::move( cur ) ) ) {
      auto lg = grouper.largestGap( g );
      auto& sg = lg.first;
      if ( sg.empty() ) {
        for ( auto i : g )
          group[i] = ngroups;
        ++ngroups;
        continue;
      }
      const auto mid = sg.begin() + lg.second;
      todo.emplace_back( mid, sg.end() );
      todo.emplace_back( sg.begin(), mid );
    }
  }
  //Number the groups by smallest item:
  Idx renum( ngroups, none );
  std::size_t next = 0;
  std::vector<std::size_t> res( n );
  for ( auto i : ncrange( n ) ) {
    auto& r = renum[group[repr[i]]];
    if ( r == none )
      r = next++;
    res[i] = r;
  }
  return res;
}
