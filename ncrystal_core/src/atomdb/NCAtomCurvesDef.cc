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

#include "NCAtomCurvesDef.hh"
#include "NCAtomCurvesData.hh"
#include "NCrystal/internal/atomdb/NCAtomDB.hh"
#include "NCrystal/internal/utils/NCAtomUtils.hh"
#include "NCrystal/internal/utils/NCIter.hh"

namespace NC = NCrystal;
namespace NCAC = NCrystal::AtomCurves;

namespace NCRYSTAL_NAMESPACE {
  namespace AtomCurves {
    namespace {

      using Cplx = Resonance::Cplx;

      //Range of data for given Z:
      Span<const AtomCurvesData::Nuclide> findNuclides( unsigned Z )
      {
        auto begin = std::begin( AtomCurvesData::nuclides );
        auto end = std::end( AtomCurvesData::nuclides );
        begin = std::find_if( begin, end, [Z]( const auto& n )
                              { return n.z == Z; } );
        end = std::find_if( begin, end, [Z]( const auto& n )
                            { return n.z != Z; } );
        return { begin, end };
      }

      Nuclide readNuclide( const AtomCurvesData::Nuclide& data, double fraction )
      {
        Nuclide res;
        res.fraction = fraction;
        const float * it = data.data;
        auto next = [&it]() { return static_cast<double>( *it++ ); };
        auto nextCount = [&it]() { return static_cast<unsigned>( *it++ ); };
        res.awr = next();
        res.nstates = nextCount();
        nc_assert( res.nstates == 1 || res.nstates == 2 );
        for ( auto i : ncrange( res.nstates ) )
          res.weights[i] = next();
        if ( res.nstates == 2 )
          res.weights[1] = 1.0-res.weights[0];//floats do not add up to exactly 1
        else
          res.weights[0] = 1.0;
        for ( auto istate : ncrange( res.nstates+1 ) ) {
          for ( auto n = nextCount(); n; --n ) {
            Resonance r;
            r.ekin = next();
            r.hw = next();
            r.state = istate < res.nstates ? static_cast<int>( istate ) : -1;
            r.abs[0] = next();
            r.abs[1] = next();
            const double re = next();
            r.b = Cplx( re, next() );
            res.resonances.push_back( r );
          }
        }
        auto nextSpline = [&nextCount,&next]( double (*fctx)( double ),
                                              double (*fcty)( double ),
                                              Spline::Ends ends )
        {
          const auto n = nextCount();
          VectD x, y;
          x.reserve( n );
          y.reserve( n );
          for ( auto i : ncrange( n ) ) {
            (void)i;
            x.push_back( fctx( next() ) );
            y.push_back( fcty( next() ) );
          }
          return Spline( std::move(x), std::move(y), ends );
        };
        auto fctsqrt = []( double x ) { return std::sqrt( x ); };
        auto fctlog = []( double x ) { return std::log( x ); };
        auto fctsame = []( double x ) { return x; };
        for ( auto i : ncrange( 2+2*res.nstates ) )
          res.smooth[i] = nextSpline( fctsqrt, fctsame, Spline::Ends::Halfway );
        for ( auto& a : res.average )
          a = nextSpline( fctlog, fctlog, Spline::Ends::Natural );
        nc_assert_always( it == data.data + data.n );

        //The product of two resonances is a sum of the same two. With p=E0-i*W,
        //the coefficient is the sum over all i of b*conj(b_i)/(conj(p_i)-p):
        for ( auto& r : res.resonances ) {
          Cplx sum = 0.0;
          for ( auto& o : res.resonances )
            if ( r.state >= 0 && o.state == r.state )
              sum += std::conj( o.b )/Cplx( o.ekin-r.ekin, o.hw+r.hw );
          r.bsq = r.b*sum;
        }
        return res;
      }

      //The average shape of a resonance, which can be made wider:
      struct CplxShape { Cplx abs, scat; };
      CplxShape shapeOf( const Resonance& r, double a, double ekin,
                         double wider = 0.0 )
      {
        const Cplx s = std::sqrt( Cplx( r.ekin, -( r.hw+wider ) ) );
        const auto p = calcShape( ekin, std::sqrt( ekin ), s.real(), s.imag(),
                                  a, 1.0/std::sqrt( a ) );
        return { Cplx( p.re[0].v, p.im[0].v ), Cplx( p.re[1].v, p.im[1].v ) };
      }

      //All sums at kRefTemp, one term at a time and without derivatives. All
      //resonances can be made wider. This gives an average over energies around
      //ekin with a Lorentzian of that half width, since P is an analytic
      //function in the upper half plane.
      Sums simpleSums( const DefinitionData& def, double ekin,
                       double wider = 0.0 )
      {
        Sums res;
        for ( auto& n : def.nuclides ) {
          const double a = n.thermal( kRefTemp ), escat = ekin+2.0*a;
          res.abs.v += n.fraction*n.evalSmooth( 0, ekin+a ).v;
          res.scat.v += n.fraction*n.evalSmooth( 1, escat ).v;
          //Sums of b*P, of b*((E0-i*W-escat)*P-1), and of 2*Re(bsq*P):
          struct { Cplx b, db; double bsq = 0.0; } sums[2];
          for ( auto& r : n.resonances ) {
            const auto s = shapeOf( r, a, ekin, wider );
            res.abs.v += n.fraction*( r.abs[0]*s.abs.real()
                                      + r.abs[1]*s.abs.imag() );
            if ( r.state < 0 ) {
              res.scat.v += n.fraction*( r.b.real()*s.scat.real()
                                         + r.b.imag()*s.scat.imag() );
              continue;
            }
            auto& sum = sums[r.state];
            sum.b += r.b*s.scat;
            sum.db += r.b*( Cplx( r.ekin-escat, -( r.hw+wider ) )*s.scat
                             - 1.0 );
            sum.bsq += 2.0*( r.bsq*s.scat ).real();
          }
          for ( auto i : ncrange( n.nstates ) ) {
            const auto& sum = sums[i];
            const double w = n.fraction*n.weights[i];
            const auto sre = n.evalSmooth( 2+2*i, escat );
            const auto sim = n.evalSmooth( 3+2*i, escat );
            const Cplx b0( sre.v, sim.v ), slope( sre.d, sim.d );
            res.re.v += w*( b0.real()+sum.b.real() );
            res.im.v += w*( b0.imag()+sum.b.imag() );
            //The smooth part changes within the thermal motion. As if linear in
            //E, with 2*a*E the variance of the energy:
            const double linear = ( 2.0*a*ekin*std::norm( slope )
                                    + 2.0*( std::conj( slope )*sum.db ).real() );
            const double cross = 2.0*( std::conj( b0 )*sum.b ).real();
            res.scat.v += k4Pi*w*( std::norm( b0 ) + cross + sum.bsq + linear );
            res.rest.v += k4Pi*w*( sum.bsq - std::norm( sum.b ) + linear );
          }
        }
        return res;
      }

      void adjustAbsorption( DefinitionData& def, double abs_sqrte )
      {
        //What the resonances below kMaxEkin and all else provide:
        struct Share { double value; double * factor; };
        std::vector<Share> shares;
        std::vector<std::pair<Resonance*,double>> factors;
        std::size_t nmax = 0;
        for ( auto& n : def.nuclides )
          nmax += n.resonances.size();
        factors.reserve( nmax );//no reallocation, for the pointers in shares
        double total = 0.0, sumres = 0.0, otherfactor = 1.0;
        for ( auto& n : def.nuclides ) {
          const double a = n.thermal( kRefTemp );
          total += n.fraction*n.evalSmooth( 0, kRefEkin+a ).v;
          for ( auto& r : n.resonances ) {
            const Cplx shape = shapeOf( r, a, kRefEkin ).abs;
            const double x = n.fraction*r.abs[1]*shape.imag();
            total += n.fraction*r.abs[0]*shape.real() + x;
            if ( x > 0.0 && r.ekin < kMaxEkin ) {
              sumres += x;
              factors.emplace_back( &r, 1.0 );
              shares.push_back( Share{ x, &factors.back().second } );
            }
          }
        }
        const double other = ncmax( 0.0, total-sumres );
        if ( other > 0.0 )
          shares.push_back( Share{ other, &otherfactor } );

        //Factors are 1+f*value, but not negative. Those which become zero are
        //taken out:
        double missing = abs_sqrte - total;
        while ( !shares.empty() ) {
          double sumsq = 0.0;
          for ( auto& s : shares )
            sumsq += s.value*s.value;
          const double f = missing/sumsq;
          for ( auto& s : shares )
            *s.factor = ncmax( 0.0, 1.0+f*s.value );
          auto it = std::stable_partition( shares.begin(), shares.end(),
                                           []( const Share& s )
                                           { return *s.factor > 0.0; } );
          if ( it == shares.end() )
            break;
          for ( auto i = it; i != shares.end(); ++i )
            missing += i->value;
          shares.erase( it, shares.end() );
        }
        for ( auto& f : factors )
          f.first->abs[1] *= f.second;
        for ( auto& n : def.nuclides )
          n.smooth[0].addConstant( ( otherfactor-1.0 )*other );

        //The factor at kMaxEkin for the averages above it:
        double avr = 0.0;
        for ( auto& n : def.nuclides )
          avr += n.fraction*n.evalAverage( 0, kMaxEkin ).v;
        if ( avr > 0.0 )
          def.avrAbsFactor = ncmax( 0.0, 1.0+( otherfactor-1.0 )*other/avr );
      }

      void adjustScattering( DefinitionData& def, double b, double inc )
      {
        //The scattering length of each spin state, and their spread:
        struct State { double w, b, b1keV; Spline * smooth; };
        std::vector<State> states;
        double bmean = 0.0, var = 0.0;
        for ( auto& n : def.nuclides ) {
          const double a = n.thermal( kRefTemp );
          for ( auto i : ncrange( n.nstates ) ) {
            State s{ n.fraction*n.weights[i],
                     n.evalSmooth( 2+2*i, kRefEkin+2.0*a ).v,
                     n.evalSmooth( 2+2*i, kMaxEkin ).v,
                     &n.smooth[2+2*i] };
            for ( auto& r : n.resonances )
              if ( r.state == static_cast<int>( i ) )
                s.b += ( r.b*shapeOf( r, a, kRefEkin ).scat ).real();
            states.push_back( s );
            bmean += s.w*s.b;
          }
        }
        for ( auto& s : states ) {
          var += k4Pi*s.w*ncsquare( s.b-bmean );
          s.smooth->addConstant( b-bmean );
        }

        //The incoherent cross section changes by var*(2x+x^2):
        Sums sums;
        Values v;
        auto missing = [&def,&sums,&v,inc]()
        {
          sums = simpleSums( def, kRefEkin );
          v = valuesFromSums( def, sums, kRefEkin );
          return inc - v.inc.v;
        };
        double miss = missing(), x = 0.0;
        if ( var > 1e-9 ) {
          x = ncmin( 3.0, std::sqrt( ncmax( 0.0, 1.0+miss/var ) )-1.0 );
          for ( auto& s : states )
            s.smooth->addConstant( x*( s.b-bmean ) );
          miss = missing();
        }
        if ( miss > 0.0 ) {
          def.incAdd = miss;
        } else {
          const double incref = v.inc.v - ncmax( 0.0, sums.rest.v );
          if ( incref > 1e-9 ) {
            def.incRef = incref;
            def.incChange = ncmax( miss, -incref );
          }
        }
        missing();
        def.scatRef = ( k4Pi*( ncsquare( sums.re.v ) + ncsquare( sums.im.v ) )
                        + v.inc.v );

        //The factor at kMaxEkin for the averages above it:
        double avr = 0.0, add = def.incAdd + def.incChange;
        for ( auto& n : def.nuclides )
          avr += n.fraction*n.evalAverage( 1, kMaxEkin ).v;
        for ( auto& s : states ) {
          const double shift = b - bmean + x*( s.b-bmean );
          add += k4Pi*s.w*shift*( 2.0*s.b1keV + shift );
        }
        nc_assert_always( avr > 0.0 );
        def.avrScatFactor = ncmax( 0.5, 1.0+add/avr );
      }
    }
  }
}

NCAC::Spline::Spline( VectD x, VectD y, Ends ends )
  : m_x( std::move(x) ), m_y( std::move(y) ), m_d2( m_x.size(), 0.0 )
{
  nc_assert( m_x.size() == m_y.size() );
  nc_assert( m_x.size() < 2 || nc_is_grid( m_x ) );
  const std::size_t n = m_x.size();
  if ( n < 3 )
    return;
  auto h = [this]( std::size_t i ) { return m_x[i+1]-m_x[i]; };
  auto kink = [this,&h]( std::size_t i )
  {
    return ( m_y[i+1]-m_y[i] )/h(i) - ( m_y[i]-m_y[i-1] )/h(i-1);
  };
  //Points where the second derivative is known already:
  std::size_t first = 0, last = n-1;
  if ( ends == Ends::Halfway ) {
    ++first;
    --last;
    for ( auto i : { first, last } )
      m_d2[i] = 2.0*kink(i)/( h(i-1)+h(i) );
  }
  //Tridiagonal equations for continuous slopes:
  VectD c( n, 0.0 );
  for ( std::size_t i = first+1; i < last; ++i ) {
    const double f = 1.0/( ( h(i-1)+h(i) )/3.0 - h(i-1)/6.0*c[i-1] );
    c[i] = h(i)/6.0*f;
    m_d2[i] = ( kink(i) - h(i-1)/6.0*m_d2[i-1] )*f;
  }
  for ( std::size_t i = last; i > first+1; --i )
    m_d2[i-1] -= c[i-1]*m_d2[i];
  if ( ends == Ends::Halfway ) {
    m_d2.front() = n > 3 ? 2.0*m_d2[1]-m_d2[2] : m_d2[1];
    m_d2.back() = n > 3 ? 2.0*m_d2[n-2]-m_d2[n-3] : m_d2[1];
  }
}

NCAC::ValDer NCAC::Spline::eval( double x ) const
{
  if ( m_x.size() < 2 )
    return { m_x.empty() ? 0.0 : m_y.front(), 0.0 };
  const auto it = std::upper_bound( std::next( m_x.begin() ),
                                    std::prev( m_x.end() ), x );
  const std::size_t j = std::distance( m_x.begin(), it ), i = j-1;
  const double h = m_x[j]-m_x[i], h6 = h/6.0;
  const double t = ncmin( x, m_x.back() );
  const double b = ( t-m_x[i] )/h, a = 1.0-b;
  const double d = ( m_y[j]-m_y[i] )/h + h6*( ( 1.0-3.0*a*a )*m_d2[i]
                                              +( 3.0*b*b-1.0 )*m_d2[j] );
  return { a*m_y[i] + b*m_y[j] + h*h6*( ( a*a-1.0 )*a*m_d2[i]
                                        +( b*b-1.0 )*b*m_d2[j] ) + ( x-t )*d,
           d };
}

void NCAC::Spline::addConstant( double c )
{
  if ( m_x.empty() )
    m_x = m_y = m_d2 = VectD( 1, 0.0 );
  for ( auto& y : m_y )
    y += c;
}

NCAC::ValDer NCAC::Nuclide::evalSmooth( unsigned i, double ekin ) const
{
  const double r = std::sqrt( ncmax( ekin, kMinEkin ) );
  const auto v = smooth[i].eval( r );
  return { v.v, 0.5*v.d/r };
}

NCAC::ValDer NCAC::Nuclide::evalAverage( unsigned i, double ekin ) const
{
  const auto& x = average[i].x();
  if ( x.empty() )
    return {};
  const double t = std::log( ekin );
  const auto v = average[i].eval( ncclamp( t, x.front(), x.back() ) );
  const double y = std::exp( v.v );
  return { y, t > x.front() && t < x.back() ? y*v.d/ekin : 0.0 };
}

NCAC::Values NCAC::valuesFromSums( const DefinitionData& def, const Sums& s,
                                   double ekin )
{
  Values v;
  v.abs = positive( s.abs );
  v.re = s.re;
  constexpr double k = 1.0/( kFadeRest[1]-kFadeRest[0] );
  const auto fade = smoothStep( ( ekin-kFadeRest[0] )*k, k );
  const auto coh = k4Pi*( s.re*s.re + s.im*s.im );
  const auto notcoh = positive( s.scat - coh );
  auto rest = ( ValDer{ 1.0, 0.0 }-fade )*positive( s.rest );
  if ( rest.v > notcoh.v )
    rest = notcoh;//s.rest is less precise
  v.inc = notcoh - rest;
  //Add incChange*h(inc/incRef), with h(u)=u for u<1 and 2-1/u above:
  const double u = v.inc.v/def.incRef;
  if ( u > 1.0 )
    v.inc = { v.inc.v + def.incChange*( 2.0-1.0/u ),
              v.inc.d*( 1.0 + def.incChange/( def.incRef*u*u ) ) };
  else
    v.inc = ( 1.0 + def.incChange/def.incRef )*v.inc;
  v.inc = positive( v.inc + rest );
  v.inc.v += def.incAdd;
  //All else which the optical theorem gives is added to all scattering lengths,
  //which does not change the incoherent part:
  const auto scat = coh + v.inc;
  v.im = v.abs;
  if ( scat.v > def.scatRef ) {
    const double r = std::sqrt( ekin );
    v.im += def.free2bound*( ValDer{ scat.v-def.scatRef, scat.d }
                             *ValDer{ r, 0.5/r } );
  }
  v.im = AtomUtils::const_xssqrte2imscatlen*v.im;
  v.scat = k4Pi*( v.re*v.re + v.im*v.im ) + v.inc;
  return v;
}

NCAC::Values NCAC::averageValues( const DefinitionData& def, double ekin )
{
  constexpr double kLastFactorEkin = 1e5;
  Values v;
  for ( auto& n : def.nuclides ) {
    v.abs += n.fraction*n.evalAverage( 0, ekin );
    v.scat += n.fraction*n.evalAverage( 1, ekin );
  }
  const ValDer one{ 1.0, 0.0 };
  const auto left = one - smoothLogStep( ekin, kMaxEkin, kLastFactorEkin );
  v.abs = ( one + ( def.avrAbsFactor-1.0 )*left )*v.abs;
  v.scat = ( one + ( def.avrScatFactor-1.0 )*left )*v.scat;
  //All parts of scattering change by the same factor:
  const double r = std::sqrt( v.scat.v );
  const ValDer root{ r, 0.5*v.scat.d/r };
  v.re = def.avrRe*root;
  v.im = def.avrIm*root;
  v.inc = def.avrInc*v.scat;
  return v;
}

std::shared_ptr<const NCAC::DefinitionData>
NCAC::createDefinitionData( const AtomDataBuilder::ElementBuilder& atom )
{
  auto res = std::make_shared<DefinitionData>();
  auto& def = *res;
  double sumw = 0.0;
  for ( auto& e : findNuclides( atom.Z ) ) {
    const double w = ( atom.A
                       ? ( e.a == atom.A ? 1.0 : 0.0 )
                       : AtomDB::getNaturalAbundance( e.z, e.a ) );
    if ( !( w > 0.0 ) )
      continue;
    def.nuclides.push_back( readNuclide( e, w ) );
    sumw += w;
  }
  if ( def.nuclides.empty() )
    return nullptr;
  for ( auto& n : def.nuclides ) {
    n.fraction /= sumw;
    def.free2bound += n.fraction*ncsquare( n.awr/( n.awr+1.0 ) );
  }
  adjustAbsorption( def, atom.captureXS.dbl()*std::sqrt( kRefEkin ) );
  adjustScattering( def, 0.1*atom.coherentScatLen.value,
                    atom.incoherentXS.dbl() );
  {
    const double e = 0.75*kMaxEkin;
    const auto v = valuesFromSums( def, simpleSums( def, e, 0.25*kMaxEkin ), e );
    const double k = 1.0/v.scat.v, r = std::sqrt( k );
    def.avrRe = v.re.v*r;
    def.avrIm = v.im.v*r;
    def.avrInc = v.inc.v*k;
  }
  return res;
}

bool NCAC::sameDefinitionData( const DefinitionData& a, const DefinitionData& b )
{
  if ( &a == &b )
    return true;
  if ( a.nuclides.size() != b.nuclides.size() )
    return false;
  for ( auto i : ncrange( a.nuclides.size() ) )
    if ( a.nuclides[i].resonances.size() != b.nuclides[i].resonances.size() )
      return false;
  //All else follows from this and the constants of the atom:
  for ( auto i : ncrange( a.nuclides.size() ) ) {
    const auto &na = a.nuclides[i], &nb = b.nuclides[i];
    if ( na.fraction != nb.fraction || na.awr != nb.awr
         || na.nstates != nb.nstates || na.weights[0] != nb.weights[0]
         || !std::equal( std::begin(na.smooth), std::end(na.smooth),
                         std::begin(nb.smooth) )
         || !std::equal( std::begin(na.average), std::end(na.average),
                         std::begin(nb.average) )
         || !std::equal( na.resonances.begin(), na.resonances.end(),
                         nb.resonances.begin(),
                         []( const Resonance& ra, const Resonance& rb )
                         {
                           return ( ra.ekin == rb.ekin && ra.hw == rb.hw
                                    && ra.state == rb.state
                                    && ra.abs[0] == rb.abs[0]
                                    && ra.abs[1] == rb.abs[1]
                                    && ra.b == rb.b );
                         } ) )
      return false;
  }
  return true;
}
