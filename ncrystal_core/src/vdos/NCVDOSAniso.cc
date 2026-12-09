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

#include "NCrystal/internal/vdos/NCVDOSAniso.hh"
#include "NCrystal/internal/utils/NCMath.hh"
#include "NCrystal/internal/utils/NCGaussLegendre.hh"
#include "NCrystal/core/NCSmallVector.hh"

#include <functional>

namespace NC = NCrystal;

NC::VDOS::DisplacementShapes::DisplacementShapes( std::vector<Entry> v )
{
  if ( v.empty() )
    NCRYSTAL_THROW( BadInput, "DisplacementShapes: no entries" );
  for ( auto& e : v ) {
    if ( !( e.weight > 0.0 ) || !std::isfinite( e.weight ) )
      NCRYSTAL_THROW2( BadInput, "DisplacementShapes: invalid weight "
                       << e.weight );
    e.l.validate();
    //Eigenvalues differing only at the level of numerical noise (e.g. those
    //of tensors that are uniaxial by site symmetry) are made identical,
    //which keeps the mean:
    constexpr double kSnap = 1e-10;
    if ( e.l[2] - e.l[0] <= kSnap * e.l[2] ) {
      e.l = { 1.0, 1.0, 1.0 };
    } else {
      for ( int i = 0; i < 2; ++i ) {
        if ( e.l[i+1] - e.l[i] <= kSnap * e.l[2] ) {
          const double mean = 0.5 * ( e.l[i] + e.l[i+1] );
          e.l[i] = e.l[i+1] = mean;
        }
      }
    }
  }
  //Sort on (eigenvalues,weight), so merging and normalisation below sum the
  //weights in an order independent of the input order:
  std::sort( v.begin(), v.end(),
             []( const Entry& a, const Entry& b )
             {
               return ( a.l != b.l ? a.l < b.l : a.weight < b.weight );
             } );
  double wsum = 0.0;
  for ( const auto& e : v ) {
    wsum += e.weight;
    if ( !m_entries.empty() && m_entries.back().l == e.l )
      m_entries.back().weight += e.weight;
    else
      m_entries.push_back( e );
  }
  for ( auto& e : m_entries )
    e.weight /= wsum;
}

bool NC::VDOS::DisplacementShapes::isotropic() const
{
  return m_entries.size() == 1 && m_entries.front().l[0] == 1.0
    && m_entries.front().l[2] == 1.0;
}

namespace NCRYSTAL_NAMESPACE {
  namespace VDOS {
    namespace {

      //log of f(s,n)/f(n,n) with f(s,n)=exp(-s)s^n/n!, written without
      //cancellation for s near n:
      double logRho( double s, double nd )
      {
        const double d = s - nd;
        return ( ncabs( d ) < 0.5 * nd
                 ? ncfma( nd, std::log1p( d / nd ), -d )
                 : ncfma( nd, std::log( s / nd ), -d ) );
      }

      //Root of the monotonic function f on [a,b] (f(a) and f(b) of opposite
      //signs), by bisection to the relative precision rtol.
      template<class TFct>
      double bisectRoot( const TFct& f, double a, double b,
                         double rtol = 1e-12 )
      {
        const bool fa_neg = f( a ) < 0.0;
        for ( int i = 0; i < 200 && ncabs( b - a ) > rtol * ncabs( b ); ++i ) {
          const double m = 0.5 * ( a + b );
          if ( ( f( m ) < 0.0 ) == fa_neg )
            a = m;
          else
            b = m;
        }
        return 0.5 * ( a + b );
      }

      //Integral of p(lambda)*f(x*lambda,n)/f(n,n) over the lambda density p of
      //one displacement shape, returned as its log, along with the first two
      //moments of lambda under these weights.
      struct ShapeIntegral { double logI, m1, m2; };

      //Accumulates the sums for ShapeIntegral, relative to exp(logref):
      struct Sums {
        double logref;
        double s0 = 0.0, s1 = 0.0, s2 = 0.0;
        void add( double w, double lambda, double logrho )
        {
          const double v = w * std::exp( logrho - logref );
          s0 += v;
          const double vl = v * lambda;
          s1 += vl;
          s2 = ncfma( vl, lambda, s2 );
        }
        ShapeIntegral result() const
        {
          nc_assert( s0 > 0.0 );
          return { logref + std::log( s0 ), s1 / s0, s2 / s0 };
        }
      };

      //Integration window [s_lo,s_hi] of s=x*lambda within [sa,sb]: outside
      //it, f(s,n) is below exp(-kWindowLog) times its maximum on [sa,sb].
      //The window ends are found by bisection to a relative precision of
      //1e-4 (rounded outwards), which is ample for this purpose.
      constexpr double kWindowLog = 50.0;
      struct Window { double s_lo, s_hi, logmax; };
      Window integrationWindow( double sa, double sb, double nd )
      {
        nc_assert( sa > 0.0 && sb > sa );
        const double spk = ncclamp( nd, sa, sb );
        const double logmax = logRho( spk, nd );
        const double target = logmax - kWindowLog;
        auto f = [nd,target]( double s ) { return logRho( s, nd ) - target; };
        double s_lo = sa, s_hi = sb;
        if ( spk > sa && f( sa ) < 0.0 )
          s_lo = bisectRoot( f, sa, spk, 1e-4 ) * ( 1.0 - 1e-4 );
        if ( spk < sb && f( sb ) < 0.0 )
          s_hi = bisectRoot( f, spk, sb, 1e-4 ) * ( 1.0 + 1e-4 );
        return { ncmax( sa, s_lo ), ncmin( sb, s_hi ), logmax };
      }

      //Number of panels for [s_lo,s_hi], in which f(s,n) is largest at
      //s_peak: each panel is at most kPanelWidthFactor*sqrt(n+1) wide in s
      //(f(s,n) has a width of ~sqrt(n) around an interior peak), and at most
      //kPanelLogVar/|n/s_peak-1| (the decay length of f(s,n) from a peak at an
      //end of the interval; elsewhere f(s,n) is smaller and contributes less).
      //Each panel uses kGLPts-point Gauss-Legendre.
      constexpr double kPanelWidthFactor = 5.0;
      constexpr double kPanelLogVar = 5.0;
      constexpr unsigned kGLPts = 16;
      unsigned panelCount( double s_lo, double s_hi, double nd )
      {
        const double width = s_hi - s_lo;
        const double s_peak = ncclamp( nd, s_lo, s_hi );
        const double slope = ncabs( nd / s_peak - 1.0 );
        const double k = ncmax( width / ( kPanelWidthFactor
                                          * std::sqrt( nd + 1.0 ) ),
                                slope * width / kPanelLogVar );
        return static_cast<unsigned>( ncclamp( std::ceil( k ), 1.0, 1e6 ) );
      }

      //Gauss-Legendre over [va,vb] of the integration variable v, calling
      //node(v,glweight*(vb-va)/2) for each node:
      template<class TNode>
      void glPanel( double va, double vb, const TNode& node )
      {
        const auto rule = gaussLegendreRule( kGLPts );
        const double c = 0.5 * ( va + vb );
        const double h = 0.5 * ( vb - va );
        for ( unsigned i = 0; i < rule.nhalf; ++i ) {
          const double wh = rule.w[i] * h;
          node( ncfma( -h, rule.x[i], c ), wh );
          node( ncfma( h, rule.x[i], c ), wh );
        }
      }

      //Uniaxial: lambda = lp + (lz-lp)*mu^2 with mu uniform in [0,1]. Only
      //lambda in [clo,chi] is included.
      ShapeIntegral integrateUniaxial( double x, double nd, double lp,
                                       double lz, double clo, double chi )
      {
        const double dl = lz - lp;
        const double la = ncmin( lp, lz ), lb = ncmax( lp, lz );
        const double sa_range = x * la, sb_range = x * lb;
        const Window win = integrationWindow( x * ncmax( la, clo ),
                                              x * ncmin( lb, chi ), nd );
        Sums sums{ win.logmax };
        //mu at s, exact at the ends of the lambda range (s/x-lp loses all
        //precision for nearly isotropic shapes):
        const double mu_at_la = ( lp == la ? 0.0 : 1.0 );
        auto s2mu = [=]( double s )
        {
          if ( s == sa_range )
            return mu_at_la;
          if ( s == sb_range )
            return 1.0 - mu_at_la;
          return std::sqrt( ncclamp( ( s / x - lp ) / dl, 0.0, 1.0 ) );
        };
        const unsigned np = panelCount( win.s_lo, win.s_hi, nd );
        const double ds = ( win.s_hi - win.s_lo ) / np;
        for ( unsigned ip = 0; ip < np; ++ip ) {
          const double sa = ( ip == 0 ? win.s_lo : ncfma( ds, ip, win.s_lo ) );
          const double sb = ( ip + 1 == np ? win.s_hi
                              : ncfma( ds, ip + 1, win.s_lo ) );
          double mua = s2mu( sa ), mub = s2mu( sb );
          if ( mua > mub )
            std::swap( mua, mub );
          glPanel( mua, mub, [&]( double mu, double w )
          {
            const double lambda = ncfma( dl, mu * mu, lp );
            sums.add( w, lambda, logRho( x * lambda, nd ) );
          } );
        }
        return sums.result();
      }

      //Triaxial (l1<l2<l3): lambda density p(t) in terms of the complete
      //elliptic integral K (singular at l2). Each side of l2 is integrated in
      //v with |lambda-l2| = D*v^6 (smooth in v despite the log singularity),
      //and the panel touching l2 is further graded geometrically towards v=0.
      //Only lambda in [clo,chi] is included.
      ShapeIntegral integrateTriaxial( double x, double nd,
                                       const UijShape& l,
                                       double clo, double chi )
      {
        const double l1 = l[0], l2 = l[1], l3 = l[2];
        nc_assert( l1 < l2 && l2 < l3 );
        const Window win = integrationWindow( x * ncmax( l1, clo ),
                                              x * ncmin( l3, chi ), nd );
        Sums sums{ win.logmax };
        const double l31 = l3 - l1, l32 = l3 - l2, l21 = l2 - l1;
        for ( int side = 0; side < 2; ++side ) {
          //side 0: lambda in [l1,l2] (lambda = l2-D*v^6), side 1: [l2,l3]:
          const double dside = ( side == 0 ? l21 : l32 );
          const double sideA = x * ( side == 0 ? l1 : l2 );
          const double sideB = x * ( side == 0 ? l2 : l3 );
          const double sa_all = ncmax( win.s_lo, sideA );
          const double sb_all = ncmin( win.s_hi, sideB );
          if ( !( sb_all > sa_all ) )
            continue;
          const double sqrtd = std::sqrt( dside );
          //v at s, exact at the ends of the side (v=0 at l2, 1 at l1 or l3):
          auto s2v = [=]( double s )
          {
            if ( s == ( side == 0 ? sideB : sideA ) )
              return 0.0;
            if ( s == ( side == 0 ? sideA : sideB ) )
              return 1.0;
            const double r = ncclamp( ncabs( s / x - l2 ) / dside, 0.0, 1.0 );
            return std::pow( r, 1.0 / 6.0 );
          };
          auto node = [&]( double v, double w )
          {
            const double v2 = v * v;
            const double v5 = v2 * v2 * v;
            const double dv6 = dside * v5 * v;//|lambda-l2|
            const double lambda = ( side == 0 ? l2 - dv6 : l2 + dv6 );
            //Density times Jacobian 6*D*v^5. The distance to the far end of
            //the range (l3-lambda or lambda-l1) is computed without
            //cancellation, which matters for nearly isotropic shapes:
            const double other = ( side == 0 ? l32 : l21 ) + dv6;
            const double mc = ncclamp( l31 * v5 * v / other, 0.0, 1.0 );
            if ( !( mc > 0.0 ) )
              return;//v^5*K(1-v^6) vanishes as v->0 (v^6 underflowed here)
            const double jac = 6.0 * sqrtd * v5 * ncellipkc( mc )
              / ( kPi * std::sqrt( other ) );
            if ( jac > 0.0 )
              sums.add( w * jac, lambda, logRho( x * lambda, nd ) );
          };
          const unsigned np = panelCount( sa_all, sb_all, nd );
          const double ds = ( sb_all - sa_all ) / np;
          for ( unsigned ip = 0; ip < np; ++ip ) {
            const double sa = ( ip == 0 ? sa_all : ncfma( ds, ip, sa_all ) );
            const double sb = ( ip + 1 == np ? sb_all
                                : ncfma( ds, ip + 1, sa_all ) );
            //The v map puts few nodes at the far end (from l2) of a panel, so
            //the panel is split geometrically (halving the distance to l2),
            //until the map is nearly linear on each part (distances within
            //a factor of 2). A part touching l2 is split kNHalve times, and
            //its last part is graded geometrically towards v=0:
            const double sl2 = ( side == 0 ? sideB : sideA );
            const bool near_a = ncabs( sa - sl2 ) < ncabs( sb - sl2 );
            const double snear = ( near_a ? sa : sb );
            const double sfar = ( near_a ? sb : sa );
            const double dnear = ncabs( snear - sl2 );
            double dfar = ncabs( sfar - sl2 );
            double vfar = s2v( sfar );
            constexpr int kNHalve = 4;
            for ( int ih = 0; dnear < 0.5 * dfar
                    && ( dnear > 0.0 || ih < kNHalve ); ++ih ) {
              dfar *= 0.5;
              const double vmid = s2v( side == 0 ? sl2 - dfar : sl2 + dfar );
              glPanel( ncmin( vmid, vfar ), ncmax( vmid, vfar ), node );
              vfar = vmid;
            }
            const double vnear = s2v( snear );
            if ( vnear > 0.0 ) {
              glPanel( ncmin( vnear, vfar ), ncmax( vnear, vfar ), node );
              continue;
            }
            constexpr double kGrade = 0.25;
            constexpr int kNGrade = 8;
            double vhi = vfar;
            for ( int ig = 0; ig < kNGrade; ++ig ) {
              const double vlo = vhi * kGrade;
              glPanel( vlo, vhi, node );
              vhi = vlo;
            }
            glPanel( 0.0, vhi, node );
          }
        }
        return sums.result();
      }

      //log(fbar(x,n)/f(n,n)) for one displacement shape (canonical
      //eigenvalues l), and the first two moments of lambda under the integrand
      //weights. Optionally only including lambda in [clo,chi] (which must
      //overlap [l1,l3]).
      ShapeIntegral evalShape( const UijShape& l, double x, double nd,
                               double clo = 0.0, double chi = kInfinity )
      {
        if ( l[0] == l[2] )
          return { logRho( x, nd ), 1.0, 1.0 };
        if ( l[0] == l[1] )
          return integrateUniaxial( x, nd, l[0], l[2], clo, chi );
        if ( l[1] == l[2] )
          return integrateUniaxial( x, nd, l[2], l[0], clo, chi );
        return integrateTriaxial( x, nd, l, clo, chi );
      }

      //Lambda density p(lambda) of one anisotropic shape (0 outside
      //[l1,l3], infinite at the singular point: lp for uniaxial, l2 for
      //triaxial). It is monotonic on each side of the singular point.
      double lambdaDensity( const UijShape& l, double lambda )
      {
        const double l1 = l[0], l2 = l[1], l3 = l[2];
        if ( !( lambda >= l1 && lambda <= l3 ) )
          return 0.0;
        if ( l1 == l2 || l2 == l3 ) {
          const double lp = ( l1 == l2 ? l1 : l3 );
          const double d = ncabs( lambda - lp );
          return d > 0.0 ? 0.5 / std::sqrt( ( l3 - l1 ) * d ) : kInfinity;
        }
        if ( lambda == l2 )
          return kInfinity;
        if ( lambda < l2 ) {
          const double mc = ncclamp( ( l3 - l1 ) * ( l2 - lambda )
                                     / ( ( l3 - lambda ) * ( l2 - l1 ) ),
                                     0.0, 1.0 );
          return ncellipkc( mc ) / ( kPi * std::sqrt( ( l2 - l1 )
                                                      * ( l3 - lambda ) ) );
        }
        const double mc = ncclamp( ( l3 - l1 ) * ( lambda - l2 )
                                   / ( ( lambda - l1 ) * ( l3 - l2 ) ),
                                   0.0, 1.0 );
        return ncellipkc( mc ) / ( kPi * std::sqrt( ( lambda - l1 )
                                                    * ( l3 - l2 ) ) );
      }

      //Upper bound on the number of crossings of fbar(x,n) with
      //exp(logT)*f(n,n) for one anisotropic shape. In s=ln(lambda), fbar is
      //the convolution of q(s)=lambda*p(lambda) with a Polya frequency kernel
      //(the log-gamma density, whose bilateral Laplace transform is
      //Gamma(n-s)), so by the variation diminishing property fbar-c has at
      //most as many sign changes as q-c/H, with H=Gamma(n)e^n/n^n the kernel
      //integral (fbar being relative to f(n,n)). The sign changes of q-c/H
      //are counted with interval bounds (p is monotonic between l1, l2 and
      //l3, and lambda is increasing), refining by bisection in ln(lambda);
      //intervals which remain ambiguous count pessimistically. Returns 99 if
      //the refinement budget is exhausted.
      unsigned levelCrossingsBound( const UijShape& l, unsigned n, double logT )
      {
        const double nd = static_cast<double>( n );
        const double logH = std::lgamma( nd ) + nd - nd * std::log( nd );
        const double level = std::exp( logT - logH );
        auto classify = [&]( double a, double b )
        {
          const double pa = lambdaDensity( l, a );
          const double pb = lambdaDensity( l, b );
          if ( a * ncmin( pa, pb ) > level * ( 1.0 + 1e-9 ) )
            return 1;
          if ( b * ncmax( pa, pb ) < level * ( 1.0 - 1e-9 ) )
            return -1;
          return 0;
        };
        //Signs along lambda (+1 above, -1 below, 0 ambiguous), starting and
        //ending below (outside [l1,l3]):
        SmallVector<int,16> signs;
        signs.push_back( -1 );
        unsigned budget = 4000;
        SmallVector<PairDD,64> stack;
        const double bp[3] = { l[0], l[1], l[2] };
        for ( int i = 0; i < 2; ++i ) {
          if ( !( bp[i+1] > bp[i] ) )
            continue;
          stack.clear();
          stack.push_back( { bp[i], bp[i+1] } );
          while ( !stack.empty() ) {
            if ( !budget-- )
              return 99;
            const PairDD iv = stack.back();
            stack.pop_back();
            const int c = classify( iv.first, iv.second );
            if ( c != 0 || iv.second < iv.first * ( 1.0 + 1e-9 ) ) {
              if ( signs.back() != c )
                signs.push_back( c );
              continue;
            }
            const double m = std::sqrt( iv.first * iv.second );
            stack.push_back( { m, iv.second } );//processed after [a,m]
            stack.push_back( { iv.first, m } );
          }
        }
        signs.push_back( -1 );
        //Count sign changes, an ambiguous run counting 1 between opposite
        //signs and 2 between equal ones:
        unsigned count = 0;
        int last = signs.front();
        bool amb = false;
        for ( std::size_t i = 1; i < signs.size(); ++i ) {
          if ( signs[i] == 0 ) {
            amb = true;
            continue;
          }
          if ( signs[i] != last )
            count += 1;
          else if ( amb )
            count += 2;
          last = signs[i];
          amb = false;
        }
        return count;
      }

      //Lower bound on log(max_x fbar(x,n)/f(n,n)) for one shape: fbar at
      //x0=2n/(l1+l3) is at least pmin*(lb-la)*min(f(x0*la),f(x0*lb))/f(n,n),
      //with pmin the minimum of the lambda density and [la,lb] the part of
      //[l1,l3] where x0*lambda is within sqrt(n) of n (f(.,n) is unimodal).
      double logRLowerBound( const UijShape& l, double nd )
      {
        const double l1 = l[0], l2 = l[1], l3 = l[2];
        if ( l1 == l3 )
          return 0.0;
        const double logpmin
          = -std::log( 2.0 ) - 0.5 * ( std::log( l3 - l1 )
                                      + std::log( ncmax( l2 - l1, l3 - l2 ) ) );
        const double lmid = 0.5 * ( l1 + l3 );
        const double x0 = nd / lmid;
        const double rel = 1.0 / std::sqrt( nd );
        const double la = ncmax( l1, lmid * ( 1.0 - rel ) );
        const double lb = ncmin( l3, lmid * ( 1.0 + rel ) );
        return logpmin + std::log( lb - la )
          + ncmin( logRho( x0 * la, nd ), logRho( x0 * lb, nd ) );
      }

      //Solves G(x) = logT (G=log(fbar/f(n,n)), evaluated by eval) on
      //[xa,xb], where the crossing is known to be unique, G<logT at the outer
      //end (xa if lowside, else xb) and G>=logT at the inner end. Halley
      //iterations in u=ln(x) from the outer end, safeguarded by bisection (G
      //need not be monotonic). The result is moved outwards by the relative
      //accuracy, so it is never inside the exact crossing.
      template<class TEval>
      double solveBracket( const TEval& eval, double nd, double logT,
                           double xa, double xb, bool lowside,
                           double accuracy )
      {
        double ua = std::log( xa ), ub = std::log( xb );
        double u = ( lowside ? ua : ub );
        const double tol = std::sqrt( 0.1 * accuracy );
        for ( int it = 0; it < 300; ++it ) {
          const double x = std::exp( u );
          const ShapeIntegral g = eval( x );
          const double h = g.logI - logT;
          if ( h == 0.0 )
            break;
          if ( ( h < 0.0 ) == lowside )
            ua = u;
          else
            ub = u;
          const double hp = nd - x * g.m1;
          const double hpp = x * ( x * ( g.m2 - g.m1 * g.m1 ) - g.m1 );
          const double den = 2.0 * hp * hp - h * hpp;
          const double du = ( den > 0.0 ? -2.0 * h * hp / den : -h / hp );
          double un = u + du;
          if ( !( un > ua && un < ub ) ) {
            un = 0.5 * ( ua + ub );
          } else if ( ncabs( du ) < tol ) {
            u = un;
            break;
          }
          u = un;
          if ( ub - ua < 0.1 * accuracy )
            break;
        }
        const double x = std::exp( u );
        return ( lowside ? x * ( 1.0 - accuracy ) : x * ( 1.0 + accuracy ) );
      }

      //The lambda value where q=lambda*p(lambda) has its interior minimum,
      //splitting [l1,l3] into two parts on each of which q rises and then
      //falls (at most once). Returns NullOpt if q has no such minimum (it is
      //then unimodal already). For uniaxial shapes this is lambda=2*lp (only
      //for prolate shapes with l3>2*l1). For triaxial shapes q increases on
      //[l1,l2] and has at most one minimum on [l2,l3], found by golden
      //section search (q is flat there, so an error in its location changes
      //q only at second order).
      Optional<double> qSplitPoint( const UijShape& l )
      {
        const double l1 = l[0], l2 = l[1], l3 = l[2];
        if ( l2 == l3 )
          return NullOpt;//oblate: q increasing
        if ( l1 == l2 )
          return ( 2.0 * l1 < l3 ? Optional<double>( 2.0 * l1 ) : NullOpt );
        auto q = [&l]( double t ) { return t * lambdaDensity( l, t ); };
        constexpr double kG = 0.381966011250105151795;//(3-sqrt(5))/2
        double a = l2, b = l3;
        double c = a + kG * ( b - a ), d = b - kG * ( b - a );
        double qc = q( c ), qd = q( d );
        while ( b - a > 1e-14 * b ) {
          if ( qc < qd ) {
            b = d; d = c; qd = qc;
            c = a + kG * ( b - a );
            qc = q( c );
          } else {
            a = c; c = d; qc = qd;
            d = b - kG * ( b - a );
            qd = q( d );
          }
        }
        const double t = 0.5 * ( a + b );
        if ( !( t < l3 * ( 1.0 - 1e-12 ) ) || !( q( t ) < q( l3 ) ) )
          return NullOpt;//q decreasing all the way to l3
        return t;
      }

      //Search for the outermost x with G(x)>=logT (the smallest if lowside,
      //else the largest), for one anisotropic shape whose fbar can cross the
      //threshold more than twice. The search is in [xout,xin] (lowside) or
      //[xin,xout], with G(xin)>=logT and G(xout)<logT.
      //
      //fbar is split into the parts from lambda below and above the
      //qSplitPoint. On each part q rises and then falls, so by the variation
      //diminishing property (see levelCrossingsBound) the part has a single
      //peak in x, and the sign of its slope dG/du=n-x*m1 tells on which side
      //of the peak a point is. On an interval [a,b], the maximum of a part is
      //thus at b (if increasing at b), at a (if decreasing at a), or else
      //bounded by integrating its slope bound (m1 decreases with x). Intervals
      //are bisected (outer half first) and discarded when the sum of these
      //bounds is below logT. When both parts are monotonic in the same
      //direction on an interval, so is fbar, and solveBracket finds the
      //unique crossing.
      //
      //If the interval becomes tiny (or the budget is used up), its outer end
      //is returned, which is never inside the crossing.
      double searchEdgeSplit( const UijShape& l, double nd, double logT,
                              double xin, double xout, double lsplit,
                              bool lowside, double accuracy )
      {
        struct Pt { double x; ShapeIntegral p[2]; double logI; };
        auto evalPt = [&]( double x )
        {
          Pt pt;
          pt.x = x;
          pt.p[0] = evalShape( l, x, nd, 0.0, lsplit );
          pt.p[1] = evalShape( l, x, nd, lsplit, kInfinity );
          const double mx = ncmax( pt.p[0].logI, pt.p[1].logI );
          pt.logI = mx + std::log( std::exp( pt.p[0].logI - mx )
                                   + std::exp( pt.p[1].logI - mx ) );
          return pt;
        };
        auto eval = [&l,nd]( double x ) { return evalShape( l, x, nd ); };
        auto slope = [nd]( const Pt& pt, int i )
        {
          return nd - pt.x * pt.p[i].m1;
        };
        unsigned budget = 2000;
        //Returns the outermost x>=logT in [a,b] (a<b), or NullOpt if none:
        std::function<Optional<double>(const Pt&,const Pt&)> search;
        search = [&]( const Pt& a, const Pt& b ) -> Optional<double>
        {
          const Pt& outer = ( lowside ? a : b );
          const Pt& inner = ( lowside ? b : a );
          if ( outer.logI >= logT )
            return outer.x;
          bool incr = true, decr = true;
          double bnd[2];
          const double du = std::log( b.x / a.x );
          for ( int i = 0; i < 2; ++i ) {
            const bool inc_i = slope( b, i ) >= 0.0;
            const bool dec_i = slope( a, i ) <= 0.0;
            incr = incr && inc_i;
            decr = decr && dec_i;
            if ( inc_i ) {
              bnd[i] = b.p[i].logI;
            } else if ( dec_i ) {
              bnd[i] = a.p[i].logI;
            } else {
              bnd[i] = ncmin( a.p[i].logI
                              + ( nd - a.x * b.p[i].m1 ) * du,
                              b.p[i].logI
                              + ( b.x * a.p[i].m1 - nd ) * du );
            }
          }
          const double mx = ncmax( bnd[0], bnd[1] );
          if ( mx + std::log( std::exp( bnd[0] - mx )
                              + std::exp( bnd[1] - mx ) ) < logT )
            return NullOpt;
          //fbar monotonic, increasing towards the inner end:
          if ( lowside ? incr : decr ) {
            if ( inner.logI < logT )
              return NullOpt;
            return solveBracket( eval, nd, logT, a.x, b.x, lowside,
                                 accuracy );
          }
          if ( du < 0.1 * accuracy || !budget-- )
            return ( lowside ? a.x * ( 1.0 - accuracy )
                     : b.x * ( 1.0 + accuracy ) );
          const Pt m = evalPt( std::sqrt( a.x * b.x ) );
          auto r = ( lowside ? search( a, m ) : search( m, b ) );
          if ( r.has_value() )
            return r;
          return ( lowside ? search( m, b ) : search( a, m ) );
        };
        const Pt pin = evalPt( xin ), pout = evalPt( xout );
        auto r = ( lowside ? search( pout, pin ) : search( pin, pout ) );
        nc_assert_always( r.has_value() );//G(xin)>=logT
        return r.value();
      }

      //Edges for the threshold G=logT (G=log(fbar/f(n,n)), logT<0) of one
      //anisotropic shape: the smallest and largest x with G(x)>=logT, moved
      //outwards by the relative accuracy. G(xin)>=logT is required. fbar is
      //below exp(logT)*f(n,n) outside [iso.first/l3,iso.second/l1] (iso being
      //the isotropic edges for the threshold), which bounds the search. If
      //fbar crosses the threshold at most twice, each edge is the unique
      //crossing between xin and that bound, otherwise searchEdgeSplit is used.
      PairDD edgesSingle( const UijShape& l, unsigned n, double logT,
                          double accuracy, double xin )
      {
        nc_assert( logT < 0.0 && l[0] < l[2] );
        const double nd = static_cast<double>( n );
        const auto iso = rangeXNexpMX( n, std::exp( logT ), accuracy );
        const double xoutlo = ncmin( xin, iso.first / l[2] );
        const double xouthi = ncmax( xin, iso.second / l[0] );
        Optional<double> lsplit;
        if ( levelCrossingsBound( l, n, logT ) > 2 )
          lsplit = qSplitPoint( l );
        if ( !lsplit.has_value() ) {
          auto eval = [&l,nd]( double x ) { return evalShape( l, x, nd ); };
          return PairDD( solveBracket( eval, nd, logT, xoutlo, xin, true,
                                       accuracy ),
                         solveBracket( eval, nd, logT, xin, xouthi, false,
                                       accuracy ) );
        }
        return PairDD( searchEdgeSplit( l, nd, logT, xin, xoutlo,
                                        lsplit.value(), true, accuracy ),
                       searchEdgeSplit( l, nd, logT, xin, xouthi,
                                        lsplit.value(), false, accuracy ) );
      }
    }
  }
}

NC::PairDD NC::VDOS::rangeOfOrder( const DisplacementShapes& shapes,
                                   unsigned n, double eps, double accuracy )
{
  nc_assert_always( n >= 1 );
  nc_assert_always( eps > 1e-200 && eps < 1.0 );
  nc_assert_always( accuracy >= 1e-13 && accuracy <= 1e-5 );
  //The union of the ranges of the individual shapes (each relative to its
  //own peak, like for the elements of a material). For an anisotropic shape,
  //the threshold is eps*R*f(n,n), with R a lower bound on max fbar/f(n,n)
  //(reached at xin), so its range contains that of eps*max fbar:
  const double nd = static_cast<double>( n );
  PairDD res( kInfinity, 0.0 );
  for ( const auto& e : shapes.entries() ) {
    PairDD r;
    if ( e.l[0] == e.l[2] ) {
      r = rangeXNexpMX( n, eps, accuracy );
    } else {
      const double logT = std::log( eps ) + logRLowerBound( e.l, nd );
      const double xin = 2.0 * nd / ( e.l[0] + e.l[2] );
      r = edgesSingle( e.l, n, logT, accuracy, xin );
    }
    res.first = ncmin( res.first, r.first );
    res.second = ncmax( res.second, r.second );
  }
  return res;
}

NC::PairDD NC::VDOS::rangeXNexpMX(unsigned n, double eps, double accuracy ) {
  //FIXME: cache high-res results for lowest n=200 orders for a limited set of
  //eps values? That would remove another source of irreproducibilities. Or, we
  //could always use a high accuracy, and build up a cache of already returned
  //values.

  nc_assert(eps>0.0&&eps<1.0&&eps>1e-200&&n>0);
  nc_assert(accuracy>=1e-13&&accuracy<=1e-5);

  //f(x) = x^n*exp(-x) peaks at x=n. With y=x/n, f(x)=eps*f(n) becomes
  //y*exp(-y)=k with log(k)=log(eps)/n-1. In d=log(y)-log(k) this is
  //g(d)=d-exp(log(k)+d)=0 (g increasing for y<1, decreasing for y>1), solved
  //by Newton safeguarded by bisection. Working with d avoids cancellation
  //(d=y for small y) and gives the relative precision in x. The ends are
  //moved outwards by the accuracy, so the interval is never narrower than the
  //exact one.
  const double n_dbl = static_cast<double>(n);
  const double logk = std::log(eps) / n_dbl - 1.0;
  auto solve = [logk,accuracy]( double da, double db )
  {
    //Root of g in [da,db] (g(da) and g(db) of opposite signs):
    auto g = [logk]( double d ) { return d - std::exp( logk + d ); };
    const bool ga_neg = g( da ) < 0.0;
    double d = 0.5 * ( da + db );
    for ( int i = 0; i < 200; ++i ) {
      const double gd = g( d );
      if ( gd == 0.0 )
        break;
      if ( ( gd < 0.0 ) == ga_neg )
        da = d;
      else
        db = d;
      const double gp = 1.0 - std::exp( logk + d );
      double dn = ( gp != 0.0 ? d - gd / gp : 0.5 * ( da + db ) );
      if ( !( dn > ncmin( da, db ) && dn < ncmax( da, db ) ) )
        dn = 0.5 * ( da + db );
      const double step = ncabs( dn - d );
      d = dn;
      if ( step < 0.01 * accuracy || ncabs( db - da ) < 0.01 * accuracy )
        break;
    }
    return std::exp( logk + d );
  };
  //Lower root: y=k*exp(y), so d=y is in [0,1] (and y<1 means d<-log(k)).
  //Upper root: y>1 (d>-log(k)), and y=-log(k)+log(y) < 2*(1-log(k)) since
  //log(y)<y/2 for all y>0:
  const double ylo = solve( 0.0, ncmin( 1.0, -logk ) );
  const double yhi = solve( -logk, std::log( 2.0 * ( 1.0 - logk ) ) - logk );
  return { n_dbl * ylo * ( 1.0 - accuracy ),
           n_dbl * yhi * ( 1.0 + accuracy ) };
}

namespace NCRYSTAL_NAMESPACE {
  namespace VDOS {
    namespace {
      //Positive double kept as mantissa*2^exponent, so long products neither
      //underflow nor overflow:
      struct ScaledDbl {
        double m = 1.0;
        int e = 0;
        void mul( double f )
        {
          int de;
          m = std::frexp( m * f, &de );
          e += de;
        }
        void setLog( double lnval )
        {
          constexpr double kInvLn2 = 1.442695040888963407359924681001892137;
          const double l2 = lnval * kInvLn2;
          const double fl = std::floor( l2 );
          m = std::exp2( l2 - fl );
          e = static_cast<int>( fl );
        }
        double get() const { return std::ldexp( m, e ); }
      };
    }
  }
}

void NC::VDOS::uniaxialOrderWeights( double x, double lp, double lz,
                                     Span<double> out,
                                     UniaxialWeightsWork& wk )
{
#ifndef NDEBUG
  nc_assert_always( x > 0.0 && std::isfinite( x ) );
  nc_assert_always( lp > 0.0 && lz > 0.0 && lp != lz );
#endif
  //With a=x*lp, b=x*lz, F_n=fbar(x,n) is the integral over mu in [0,1] of
  //f(a+(b-a)mu^2,n). Integration by parts (using df/dt=f(t,n-1)-f(t,n),
  //t*f(t,n-1)=n*f(t,n)) gives the three-term recurrence
  //
  //  2(n+1)F_{n+1} = (1+2a+2n)F_n - 2a*F_{n-1} - f(b,n),
  //
  //and F_0 = exp(-a)*int_0^1 exp(-(b-a)mu^2) dmu (erf or Dawson). It is
  //solved as a boundary value problem (F_0 given, F=0 above a top order nt
  //far enough above the requested orders), for y_n=F_n/s_n with the scaling
  //s_0=exp(-c), s_{n+1}=s_n*t_n/(n+1), t_n=clamp(n,c,m), c=min(a,b),
  //m=max(a,b). The scaled system is diagonally dominant, so the plain
  //Thomas algorithm is stable.
  const unsigned nout = static_cast<unsigned>( out.size() );
  if ( !nout )
    return;
  const double a = x * lp, b = x * lz, d = b - a;
  const double c = ncmin( a, b ), m = ncmax( a, b );
  //y_0 = F_0/s_0:
  double y0;
  {
    const double sd = std::sqrt( ncabs( d ) );
    y0 = ( d > 0.0
           ? 0.5 * std::sqrt( kPi ) * ncerf( sd ) / sd
           : ncdawson( sd ) / sd );
  }
  //Top order: beyond max(nout,m), where f(m,n) has dropped by exp(-40)
  //relative to its value at that order (the solution error from the top
  //boundary dies out at least as fast):
  unsigned nt = ncmax( nout, static_cast<unsigned>( m ) + 1 );
  {
    double ldrop = 0.0;
    while ( ldrop > -40.0 ) {
      ldrop += std::log( m / ( nt + 1.0 ) );
      ++nt;
    }
  }
  wk.ipiv.resize( nt );
  wk.rhs.resize( nt );
  wk.sexp.resize( nt );
  //Forward elimination for rows n=1..nt (index j=n-1). Row n reads
  //  A*y_{n-1} + B*y_n + C*y_{n+1} = f(b,n)/s_n,
  //with A=-2a*n/t_{n-1}, B=1+2a+2n, C=-2t_n:
  //s_n and r_n=f(b,n)/s_n, starting from s_0=exp(-c), r_0=exp(c-b):
  ScaledDbl sg, rh;
  sg.setLog( -c );
  rh.setLog( c - b );
  double tprev = c;
  double ipivprev = 0.0, Cprev = 0.0, Rprev = 0.0;
  wk.smant.resize( nt );
  for ( unsigned j = 0; j < nt; ++j ) {
    const double n = j + 1.0;
    sg.mul( tprev / n );
    rh.mul( b / tprev );
    const double t = ncclamp( n, c, m );
    const double A = -2.0 * a * n / tprev;
    double B = 1.0 + 2.0 * a + 2.0 * n;
    double R = rh.get();
    if ( j == 0 ) {
      R -= A * y0;
    } else {
      const double w = A * ipivprev;
      B -= w * Cprev;
      R -= w * Rprev;
    }
    const double ip = 1.0 / B;
    vectAt( wk.ipiv, j ) = ip;
    vectAt( wk.rhs, j ) = R;
    vectAt( wk.smant, j ) = sg.m;
    vectAt( wk.sexp, j ) = sg.e;
    ipivprev = ip;
    Cprev = -2.0 * t;
    Rprev = R;
    tprev = t;
  }
  //Back substitution (y_{nt+1}=0) and unscaling:
  double ynext = 0.0;
  for ( unsigned j = nt; j-- > 0; ) {
    const double t = ncclamp( j + 1.0, c, m );
    const double y = ( vectAt( wk.rhs, j ) + 2.0 * t * ynext )
      * vectAt( wk.ipiv, j );
    ynext = y;
    if ( j < nout )
      out[j] = std::ldexp( y * vectAt( wk.smant, j ), vectAt( wk.sexp, j ) );
  }
}

void NC::VDOS::shapeOrderWeights( double x, const UijShape& l,
                                  Span<double> out, UniaxialWeightsWork& wk )
{
#ifndef NDEBUG
  nc_assert_always( x > 0.0 && std::isfinite( x ) );
  nc_assert_always( l[0] > 0.0 && l[0] <= l[1] && l[1] <= l[2] );
#endif
  const std::size_t nout = out.size();
  if ( l[0] == l[2] ) {
    //Isotropic: f(x,n) = exp(n*ln(x) - x - ln(n!)):
    const double lx = std::log( x );
    for ( std::size_t i = 0; i < nout; ++i ) {
      const double nd = static_cast<double>( i + 1 );
      out[i] = std::exp( ncfma( nd, lx, -x ) - std::lgamma( nd + 1.0 ) );
    }
    return;
  }
  if ( l[0] == l[1] ) {
    uniaxialOrderWeights( x, l[0], l[2], out, wk );
    return;
  }
  if ( l[1] == l[2] ) {
    uniaxialOrderWeights( x, l[2], l[0], out, wk );
    return;
  }
  //Triaxial: with the axis along the eigenvalue lc and the other two (la,lb)
  //in the plane, lambda = lc*mu^2 + (1-mu^2)*lp(phi) with
  //lp(phi) = la*cos^2(phi) + lb*sin^2(phi), so fbar is the average over phi
  //in [0,pi/2] of the uniaxial weights with lp(phi). The integrand is smooth
  //and periodic, so the midpoint rule converges exponentially. The closer
  //pair goes in the plane, and the number of nodes K follows an envelope
  //covering all ~64k cases of a survey of real kernels (33 kernels, light
  //to heavy elements, 20-1200K, vdoslux 1-5, five shapes), with the error
  //of all weights inside the fill ranges below 1e-12:
  const bool lowpair = ( l[1] - l[0] ) <= ( l[2] - l[1] );
  const double la = ( lowpair ? l[0] : l[1] );
  const double lb = ( lowpair ? l[1] : l[2] );
  const double lc = ( lowpair ? l[2] : l[0] );
  const double kkk = std::ceil( 9.22 + 3.0 * std::sqrt( x * ( lb - la ) ) );
  const unsigned K = static_cast<unsigned>( ncmax( 6.0, kkk ) );
  std::fill( out.begin(), out.end(), 0.0 );
  VectD tmp( nout );
  const double invK = 1.0 / K;
  for ( unsigned i = 0; i < K; ++i ) {
    const double phi = ( i + 0.5 ) * invK * ( 0.5 * kPi );
    const double cc = std::cos( phi );
    const double c2 = cc * cc;
    const double lp = ncfma( la, c2, lb * ( 1.0 - c2 ) );
    uniaxialOrderWeights( x, lp, lc, tmp, wk );
    for ( std::size_t j = 0; j < nout; ++j )
      out[j] += tmp[j] * invK;
  }
}

NC::VDOS::AlphaWeights::AlphaWeights( const DisplacementShapes& shapes,
                                      Span<const double> x_vals,
                                      unsigned norders, const Cfg& cfg )
{
  const std::size_t nx = x_vals.size();
#ifndef NDEBUG
  nc_assert_always( norders >= 1 );
  for ( std::size_t i = 0; i < nx; ++i ) {
    nc_assert_always( x_vals[i] >= 0.0 && std::isfinite( x_vals[i] ) );
    nc_assert_always( i == 0 || x_vals[i] > x_vals[i-1] );
  }
#endif
  //Windows of points inside the range of each order:
  m_ib.resize( norders );
  m_ie.resize( norders );
  m_offset.resize( norders + 1 );
  m_offset[0] = 0;
  for ( unsigned n = 1; n <= norders; ++n ) {
    const double cutfact = ( n <= 2 ? cfg.fill_cut_factor_g12
                             : cfg.fill_cut_factor );
    const auto r = rangeOfOrder( shapes, n, cfg.relcontriblvl * cutfact,
                                 cfg.range_accuracy );
    std::size_t ib = 0, ie = nx;
    while ( ib < ie && x_vals[ib] < r.first )
      ++ib;
    while ( ie > ib && x_vals[ie-1] > r.second )
      --ie;
    m_ib[n-1] = ib;
    m_ie[n-1] = ie;
    m_offset[n] = m_offset[n-1] + ( ie - ib );
  }
  m_data.assign( m_offset.back(), 0.0 );
  //Per point, all orders up to the highest one whose window contains it are
  //needed (the weights of all orders at one x are computed together):
  UniaxialWeightsWork wk;
  VectD w;
  for ( std::size_t i = 0; i < nx; ++i ) {
    unsigned nhi = 0;
    for ( unsigned n = norders; n >= 1; --n ) {
      if ( m_ib[n-1] <= i && i < m_ie[n-1] ) {
        nhi = n;
        break;
      }
    }
    if ( !nhi )
      continue;
    w.resize( nhi );
    for ( const auto& e : shapes.entries() ) {
      shapeOrderWeights( x_vals[i], e.l, w, wk );
      for ( unsigned n = 1; n <= nhi; ++n ) {
        if ( m_ib[n-1] <= i && i < m_ie[n-1] )
          m_data[ m_offset[n-1] + ( i - m_ib[n-1] ) ] += e.weight * w[n-1];
      }
    }
  }
}

NC::VDOS::AlphaWeights::Window
NC::VDOS::AlphaWeights::window( unsigned n ) const
{
  nc_assert( n >= 1 && n <= m_ib.size() );
  const std::size_t o = m_offset[n-1];
  return { m_ib[n-1], m_ie[n-1],
           Span<const double>( m_data.data() + o,
                               m_data.data() + m_offset[n] ) };
}

NC::Optional<NC::VDOS::DisplacementShapes>
NC::VDOS::extractDisplacementShapes( const AtomInfo& ai )
{
  std::vector<DisplacementShapes::Entry> v;
  for ( const auto& site : ai.sites() ) {
    if ( !site.uijEigenvalues.has_value() )
      return NullOpt;//uij given for all or none of the sites
    v.push_back( { static_cast<double>( site.multiplicity ),
                   site.uijEigenvalues.value().toShape() } );
  }
  if ( v.empty() )
    return NullOpt;
  DisplacementShapes res( std::move( v ) );
  if ( res.isotropic() )
    return NullOpt;
  return res;
}

double NC::VDOS::calcRelativeMsdVariance( const UijShape& l )
{
  return ( 2.0 / 15.0 ) * ( ncsquare( l[0] - 1.0 ) + ncsquare( l[1] - 1.0 )
                            + ncsquare( l[2] - 1.0 ) );
}

double NC::VDOS::calcIsotropyErrorFactor( AtomMass mass, double t_over_tdebye,
                                          bool debye_model )
{
#ifndef NDEBUG
  mass.validate();
  nc_assert_always( t_over_tdebye > 0.0 && std::isfinite( t_over_tdebye ) );
#endif
  //Tables in neutron masses and T/TDebye (from scans of the largest change of
  //the inelastic cross section, with phonon expansions at vdoslux 6):
  constexpr double kA[9] = { 1., 2., 4., 7., 9., 12., 16., 24., 56. };
  constexpr double kX[5] = { 0.01, 0.033, 0.1, 0.3, 1.0 };
  constexpr double kVDOS[9][5] = {
    { 12.7, 12., 8.8, 2.97, 0.951 },
    { 8.25, 7.85, 5.9, 2.37, 0.951 },
    { 4.75, 4.55, 3.49, 1.69, 0.951 },
    { 1.88, 1.8, 1.4, 0.755, 0.596 },
    { 1.49, 1.43, 1.11, 0.626, 0.571 },
    { 1.13, 1.09, 0.852, 0.524, 0.535 },
    { 0.861, 0.828, 0.651, 0.489, 0.476 },
    { 0.58, 0.559, 0.444, 0.46, 0.475 },
    { 0.405, 0.415, 0.404, 0.425, 0.446 } };
  constexpr double kDebye[5] = { 11.4, 10.1, 6.37, 1.46, 0.912 };
  //Position in a table, linear in the log of the coordinate (clamped):
  auto locate = []( const double * g, std::size_t n, double v,
                    std::size_t& i, double& f )
  {
    if ( !( v > g[0] ) ) { i = 0; f = 0.0; return; }
    if ( !( v < g[n-1] ) ) { i = n - 2; f = 1.0; return; }
    i = 0;
    while ( v >= g[i+1] )
      ++i;
    f = std::log( v / g[i] ) / std::log( g[i+1] / g[i] );
  };
  std::size_t ix;
  double fx;
  locate( kX, 5, t_over_tdebye, ix, fx );
  if ( debye_model )
    return kDebye[ix] + fx * ( kDebye[ix+1] - kDebye[ix] );
  std::size_t ia;
  double fa;
  locate( kA, 9, mass.dbl() * const_inv_neutron_mass_amu, ia, fa );
  auto atA = [&]( std::size_t j )
  {
    return kVDOS[j][ix] + fx * ( kVDOS[j][ix+1] - kVDOS[j][ix] );
  };
  return atA( ia ) + fa * ( atA( ia + 1 ) - atA( ia ) );
}

NC::Optional<NC::VDOS::DisplacementShapes>
NC::VDOS::snapNearlyIsotropicShapes( const DisplacementShapes& shapes,
                                     double error_factor, double threshold )
{
  std::vector<DisplacementShapes::Entry> v;
  v.reserve( shapes.entries().size() );
  for ( auto& e : shapes.entries() ) {
    v.push_back( e );
    if ( error_factor * calcRelativeMsdVariance( e.l ) < threshold )
      v.back().l = UijShape{ 1.0, 1.0, 1.0 };
  }
  DisplacementShapes res( std::move( v ) );
  if ( res.isotropic() )
    return NullOpt;
  return res;
}

NC::VDOS::PowderAveragePoints
NC::VDOS::createPowderAveragePoints( const UijShape& l,
                                     unsigned npoints_triaxial )
{
#ifndef NDEBUG
  nc_assert_always( l[0] > 0.0 && l[0] <= l[1] && l[1] <= l[2] );
  nc_assert_always( floateq( l[0] + l[1] + l[2], 3.0, 1e-12, 0.0 ) );
  nc_assert_always( npoints_triaxial == 3 || npoints_triaxial == 6
                    || npoints_triaxial == 25 );
#endif
  PowderAveragePoints res;
  if ( l[0] == l[2] ) {
    res.push_back( { 1.0, { 1.0 / 3.0, 1.0 / 3.0, 1.0 / 3.0 } } );
    return res;
  }
  if ( l[0] == l[1] || l[1] == l[2] ) {
    //Uniaxial. The fraction of the unique axis is mu^2, with mu the cosine
    //of the angle between Q and that axis, uniformly distributed in a
    //powder. The positive points of the 6 point Gauss-Legendre rule in mu
    //are exact for even polynomials in mu up to order 10, i.e. up to order
    //5 in mu^2. The other two axes share the rest equally:
    const std::size_t iunique = ( l[0] == l[1] ? 2 : 0 );
    const auto gl = gaussLegendreRule( 6 );
    for ( unsigned k = 0; k < gl.nhalf; ++k ) {
      const double f = ncsquare( gl.x[k] );
      const double rest = 0.5 * ( 1.0 - f );
      PowderAveragePoint p{ gl.w[k], { rest, rest, rest } };
      p.q2fractions[iunique] = f;
      res.push_back( p );
    }
    return res;
  }
  //Triaxial. The powder distribution of the fractions f_i is symmetric under
  //permutations of the axes, and so are the points: sets of the three
  //permutations of (1-2a,a,a), with equal weights within a set. With that
  //symmetry, all averages up to 2nd order are exact if that of f_1^2 (1/5)
  //is, which fixes a for one set. All up to 4th order are exact if those of
  //e2, e3 and e2^2 (1/5, 1/105 and 1/21, with e2=f_1*f_2+f_1*f_3+f_2*f_3 and
  //e3=f_1*f_2*f_3) are, which fixes a and the weights for two sets:
  auto addSet = [&res]( double weight, double a )
  {
    for ( std::size_t i = 0; i < 3; ++i ) {
      PowderAveragePoint p{ weight, { a, a, a } };
      p.q2fractions[i] = 1.0 - 2.0 * a;
      res.push_back( p );
    }
  };
  if ( npoints_triaxial == 25 ) {
    //5-point Gauss-Legendre rules on [0,1] in mu (cosine of the polar angle
    //from the axis of eigenvalue 2) and on [0,pi/2] in the azimuth phi, with
    //fractions (1-mu^2)cos^2(phi), (1-mu^2)sin^2(phi) and mu^2:
    const double s = 2.0 * std::sqrt( 10.0 / 7.0 );
    const double r70 = 13.0 * std::sqrt( 70.0 );
    const double x[5] = { -std::sqrt( 5.0 + s ) / 3.0, -std::sqrt( 5.0 - s ) / 3.0,
                          0.0,
                          std::sqrt( 5.0 - s ) / 3.0, std::sqrt( 5.0 + s ) / 3.0 };
    const double w[5] = { ( 322.0 - r70 ) / 900.0, ( 322.0 + r70 ) / 900.0,
                          128.0 / 225.0,
                          ( 322.0 + r70 ) / 900.0, ( 322.0 - r70 ) / 900.0 };
    for ( unsigned i = 0; i < 5; ++i ) {
      const double mu2 = ncsquare( 0.5 * ( 1.0 + x[i] ) );
      for ( unsigned j = 0; j < 5; ++j ) {
        const double c2 = ncsquare( std::cos( 0.25 * kPi * ( 1.0 + x[j] ) ) );
        res.push_back( { 0.25 * w[i] * w[j],
                         { ( 1.0 - mu2 ) * c2, ( 1.0 - mu2 ) * ( 1.0 - c2 ),
                           mu2 } } );
      }
    }
  } else if ( npoints_triaxial == 3 ) {
    addSet( 1.0 / 3.0, ( 4.0 - std::sqrt( 6.4 ) ) / 12.0 );
  } else {
    constexpr double kkk = 0.15517806306849048;
    addSet( kkk, 0.058342546870915313 );
    addSet( 1.0 / 3.0 - kkk, 0.46482382844806456 );
  }
  return res;
}

std::vector<NC::PairDD>
NC::VDOS::createRelativeMsdRule( const DisplacementShapes& shapes, unsigned n,
                                 Optional<double> axis )
{
  nc_assert_always( n >= 1 && n <= 8 );
  //The distribution of lambda as a discrete measure (x,w) with the same
  //moments up to order 15: Gauss-Legendre points in the polar cosine mu
  //(16 points are exact for even polynomials in mu up to degree 30, and 20
  //up to degree 38 as needed with the two extra degrees of n_i^2) and, for
  //triaxial shapes, 16 midpoints in the azimuthal angle over a quarter turn.
  VectD x, w;
  const auto gl = gaussLegendreRule( axis.has_value() ? 20 : 16 );
  constexpr unsigned nphi = 16;
  //Weight factor of a direction with n_i^2 values n2 along the axes with
  //eigenvalues lax:
  auto factor = [&axis]( const UijShape& lax,
                         const std::array<double,3>& n2 )
  {
    if ( !axis.has_value() )
      return 1.0;
    double f = 0.0;
    for ( unsigned i = 0; i < 3; ++i )
      if ( lax[i] == axis.value() )
        f += n2[i];
    return f;
  };
  auto add = [&x,&w]( double lam, double weight )
  {
    if ( weight > 0.0 ) {
      x.push_back( lam );
      w.push_back( weight );
    }
  };
  for ( const auto& e : shapes.entries() ) {
    const auto& l = e.l;
    if ( l[0] == l[2] ) {
      add( 1.0, e.weight * factor( l, { 1.0, 0.0, 0.0 } ) );
      continue;
    }
    const bool uniaxial = ( l[0] == l[1] || l[1] == l[2] );
    //Polar axis along the eigenvalue which differs (if uniaxial):
    const double lz = ( l[0] == l[1] ? l[2] : l[0] );
    const double la = ( l[0] == l[1] ? l[0] : l[1] );
    const double lb = ( l[0] == l[1] ? l[1] : l[2] );
    for ( unsigned i = 0; i < gl.nhalf; ++i ) {
      const double mu2 = gl.x[i] * gl.x[i];
      if ( uniaxial ) {
        add( la + ( lz - la ) * mu2,
             e.weight * gl.w[i]
             * factor( { lz, la, lb }, { mu2, 1.0 - mu2, 0.0 } ) );
        continue;
      }
      for ( unsigned j = 0; j < nphi; ++j ) {
        const double c = std::cos( ( j + 0.5 ) * ( kPiHalf / nphi ) );
        const double c2 = c * c;
        add( ( 1.0 - mu2 ) * ( la * c2 + lb * ( 1.0 - c2 ) ) + lz * mu2,
             e.weight * gl.w[i] / nphi
             * factor( { lz, la, lb }, { mu2, ( 1.0 - mu2 ) * c2,
                                         ( 1.0 - mu2 ) * ( 1.0 - c2 ) } ) );
      }
    }
  }
  const std::size_t npts = x.size();
  nc_assert_always( npts >= 1 );
  double wtot = 0.0;
  for ( auto e : w )
    wtot += e;
  for ( auto& e : w )
    e /= wtot;
  //Three-term recurrence pi_{k+1} = (x-a_k)*pi_k - b_k*pi_{k-1} of the
  //orthogonal polynomials of the measure (discrete Stieltjes procedure),
  //with their squared norms h_k. Stops early if the measure has fewer than
  //n points of support:
  VectD a, b, h;
  {
    VectD p0( npts, 0.0 ), p1( npts, 1.0 );
    double hprev = 1.0;
    for ( unsigned k = 0; k < n; ++k ) {
      StableSum sh, sxh;
      for ( std::size_t i = 0; i < npts; ++i ) {
        const double t = w[i] * p1[i] * p1[i];
        sh.add( t );
        sxh.add( t * x[i] );
      }
      const double hk = sh.sum();
      if ( k > 0 && !( hk > 1e-26 * hprev ) )
        break;
      a.push_back( sxh.sum() / hk );
      b.push_back( k > 0 ? hk / hprev : 0.0 );
      h.push_back( hk );
      for ( std::size_t i = 0; i < npts; ++i ) {
        const double p2 = ( x[i] - a.back() ) * p1[i] - b.back() * p0[i];
        p0[i] = p1[i];
        p1[i] = p2;
      }
      hprev = hk;
    }
  }
  const unsigned m = static_cast<unsigned>( a.size() );
  //pi_k(t) for k=0..m:
  auto polys = [&a,&b,m]( double t, double * out )
  {
    out[0] = 1.0;
    double pm = 0.0;
    for ( unsigned k = 0; k < m; ++k ) {
      const double pn = ( t - a[k] ) * out[k] - b[k] * pm;
      pm = out[k];
      out[k+1] = pn;
    }
  };
  //The roots of pi_j interlace those of pi_{j-1} within the support, so
  //they are found degree by degree, by bisection:
  const auto xrange = std::minmax_element( x.begin(), x.end() );
  const double xlo = *xrange.first, xhi = *xrange.second;
  const double pad = 1e-9 * ( 1.0 + ncabs( xlo ) + ncabs( xhi ) );
  VectD roots = { a.front() };
  double buf[10];
  for ( unsigned j = 2; j <= m; ++j ) {
    VectD edges = { xlo - pad };
    for ( auto r : roots )
      edges.push_back( r );
    edges.push_back( xhi + pad );
    VectD next;
    for ( unsigned i = 0; i + 1 < edges.size(); ++i ) {
      double lo = edges[i], hi = edges[i+1];
      polys( lo, buf );
      const bool neg_lo = buf[j] < 0.0;
      for ( int it = 0; it < 200; ++it ) {
        const double mid = 0.5 * ( lo + hi );
        if ( !( mid > lo && mid < hi ) )
          break;
        polys( mid, buf );
        if ( ( buf[j] < 0.0 ) == neg_lo )
          lo = mid;
        else
          hi = mid;
      }
      next.push_back( 0.5 * ( lo + hi ) );
    }
    roots = std::move( next );
  }
  //Weights (Christoffel numbers) 1/sum_{k<m}(pi_k^2/h_k):
  std::vector<PairDD> res;
  res.reserve( m );
  double ptot = 0.0;
  for ( auto r : roots ) {
    polys( r, buf );
    double s = 0.0;
    for ( unsigned k = 0; k < m; ++k )
      s += buf[k] * buf[k] / h[k];
    res.emplace_back( r, 1.0 / s );
    ptot += 1.0 / s;
  }
  for ( auto& e : res )
    e.second /= ptot;
  return res;
}
