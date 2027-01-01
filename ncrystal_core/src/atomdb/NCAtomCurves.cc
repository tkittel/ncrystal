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

#include "NCrystal/internal/atomdb/NCAtomCurves.hh"
#include "NCrystal/internal/fact_utils/NCFactoryUtils.hh"
#include "NCrystal/internal/utils/NCAtomUtils.hh"
#include "NCrystal/internal/utils/NCIter.hh"
#include "NCAtomCurvesCalc.hh"

namespace NC = NCrystal;
namespace NCAC = NCrystal::AtomCurves;

struct NC::AtomData::EnergyDependencyData final {
  Temperature temperature;
  shared_obj<const CubicCurve> abs, re, im, inc;
};

namespace NCRYSTAL_NAMESPACE {
  namespace AtomCurves {
    namespace {

      using DataSP = shared_obj<const Data>;

      DataSP createConstant( Temperature temp,
                             const std::array<double,nCurves>& values )
      {
        auto curve = []( double y )
        {
          auto res = makeSO<CubicCurve>();
          res->x = { kMinEkin, kMaxEkin };
          res->c = { y, 0.0, 0.0, 0.0 };
          return res;
        };
        return makeSO<const Data>( Data{ temp,
                                         curve( values[iAbs] ),
                                         curve( values[iRe] ),
                                         curve( -values[iIm] ),
                                         curve( values[iInc] ) } );
      }

      DataSP createFromDefinition( const DefinitionData& def, Temperature temp )
      {
        auto curves = calcCurves( def, temp );
        for ( auto& e : curves[iIm].c )
          e = -e;
        auto curve = [&curves]( unsigned i )
        {
          return makeSO<const CubicCurve>( std::move( curves[i] ) );
        };
        return makeSO<const Data>( Data{ temp, curve( iAbs ), curve( iRe ),
                                         curve( iIm ), curve( iInc ) } );
      }

      //Coefficients of a curve in an interval which does not include any of its
      //energies. Intervals must be requested in order.
      class IntervalWalker final {
      public:
        IntervalWalker( const CubicCurve& c ) : m_curve( c ) {}
        void get( double x0, double x1, double* c )
        {
          const auto& x = m_curve.x;
          while ( m_n < x.size() && x[m_n] <= x0 )
            ++m_n;
          if ( m_n == 0 || m_n == x.size() ) {
            const double * p = &m_curve.c[ m_n ? 4*( m_n-2 ) : 0 ];
            c[0] = m_n ? p[0]+p[1]+p[2]+p[3] : p[0];
            c[1] = c[2] = c[3] = 0.0;
            return;
          }
          const double * p = &m_curve.c[4*( m_n-1 )];
          const double iw = 1.0/( x[m_n]-x[m_n-1] );
          const double a = ( x0-x[m_n-1] )*iw, b = ( x1-x0 )*iw;
          c[0] = evalCubic( p, a );
          c[1] = b*( p[1] + a*( 2.0*p[2] + 3.0*p[3]*a ) );
          c[2] = b*b*( p[2] + 3.0*p[3]*a );
          c[3] = b*b*b*p[3];
        }
      private:
        const CubicCurve& m_curve;
        std::size_t m_n = 0;//number of energies which are not above the interval
      };

      //Add f times the square of a cubic, but as a cubic with the same values
      //and slopes at both ends, and return an upper bound of the error. What is
      //left out is u^2*(1-u)^2*q(u) with q quadratic, so at most max(|q|)/16.
      double addSquare( double f, const double* a, double* res )
      {
        const double q2 = a[3]*a[3];
        const double q1 = 2.0*a[2]*a[3] + 2.0*q2;
        const double q0 = 2.0*a[1]*a[3] + a[2]*a[2] + 2.0*q1 - q2;
        res[0] += f*a[0]*a[0];
        res[1] += f*2.0*a[0]*a[1];
        res[2] += f*( 2.0*a[0]*a[2] + a[1]*a[1] - q0 );
        res[3] += f*( 2.0*( a[0]*a[3] + a[1]*a[2] ) - q1 + 2.0*q0 );
        //Range of q from its Bernstein coefficients:
        return f/16.0*ncmax( ncabs( q0 ), ncabs( q0+0.5*q1 ),
                             ncabs( q0+q1+q2 ) );
      }

      DataSP createMixture( const AtomData& atom, Temperature temp )
      {
        //Averages of scattering lengths and absorption are exact. Incoherent
        //scattering is the average of incoherent_i+4pi*|b_i-b|^2.
        struct Part {
          double fraction;
          DataSP data;
          IntervalWalker curves[nCurves];
        };
        std::vector<Part> parts;
        parts.reserve( atom.nComponents() );
        VectD energies;
        for ( auto i : ncrange( atom.nComponents() ) ) {
          const auto& c = atom.getComponent( i );
          auto d = c.data->createEnergyDependencyData( temp );
          for ( const CubicCurve * e : { d->abs.get(), d->re.get(),
                                         d->im.get(), d->inc.get() } )
            energies.insert( energies.end(), e->x.begin(), e->x.end() );
          parts.push_back( Part{ c.fraction, d,
                                 { *d->abs, *d->re, *d->im, *d->inc } } );
        }
        std::sort( energies.begin(), energies.end() );
        energies.erase( std::unique( energies.begin(), energies.end() ),
                        energies.end() );

        CubicCurve res[nCurves];
        for ( auto& e : res ) {
          e.x.reserve( energies.size() );
          e.c.reserve( 4*energies.size() );
        }
        SmallVector<double,64> stack;//upper ends of intervals
        std::vector<std::array<double,4*nCurves>> cubics( parts.size() );
        for ( auto i : ncrange( energies.size()-1 ) ) {
          double e0 = energies[i];
          stack.push_back( energies[i+1] );
          while ( !stack.empty() ) {
            const double e1 = stack.back();
            double sum[nCurves][4] = {};
            for ( auto ip : ncrange( parts.size() ) ) {
              for ( auto k : ncrange( nCurves ) ) {
                double * c = &cubics[ip][4*k];
                parts[ip].curves[k].get( e0, e1, c );
                for ( auto j : ncrange( 4 ) )
                  sum[k][j] += parts[ip].fraction*c[j];
              }
            }
            double error = 0.0;
            for ( auto ip : ncrange( parts.size() ) ) {
              for ( unsigned k : { iRe, iIm } ) {
                double d[4];
                for ( auto j : ncrange( 4 ) )
                  d[j] = cubics[ip][4*k+j]-sum[k][j];
                error += addSquare( k4Pi*parts[ip].fraction, d, sum[iInc] );
              }
            }
            const double scat = ( k4Pi*( ncsquare( sum[iRe][0] )
                                         + ncsquare( sum[iIm][0] ) )
                                  + sum[iInc][0] );
            if ( error > 0.25*curveTolerance( e0 )*scat && e1-e0 > 1e-6*e1 ) {
              stack.push_back( 0.5*( e0+e1 ) );
              continue;
            }
            for ( auto k : ncrange( nCurves ) ) {
              res[k].x.push_back( e0 );
              res[k].c.insert( res[k].c.end(), std::begin( sum[k] ),
                               std::end( sum[k] ) );
            }
            e0 = e1;
            stack.pop_back();
          }
        }
        auto curve = [&res,&energies]( unsigned k )
        {
          res[k].x.push_back( energies.back() );
          res[k].x.shrink_to_fit();
          res[k].c.shrink_to_fit();
          return makeSO<const CubicCurve>( std::move( res[k] ) );
        };
        return makeSO<const Data>( Data{ temp, curve( iAbs ), curve( iRe ),
                                         curve( iIm ), curve( iInc ) } );
      }

      struct Key {
        const AtomData * atom;
        const DefinitionData * def;
        Temperature temp;
      };

      struct KeyThinner {
        using key_type = Key;
        using thinned_key_type = std::pair<std::uint64_t,double>;
        template <class TMap>
        static typename TMap::mapped_type&
        cacheMapLookup( TMap& map, const key_type& key,
                        Optional<thinned_key_type>& tkey )
        {
          if ( !tkey.has_value() )
            tkey = thinned_key_type{ key.atom->getUniqueID().value,
                                     key.temp.dbl() };
          return map[tkey.value()];
        }
      };

      class CurveFactory final
        : public CachedFactoryBase<Key,Data,30/*NStrongRefsKept*/,KeyThinner> {
      public:
        const char* factoryName() const override { return "AtomCurveFactory"; }
        std::string keyToString( const Key& key ) const override
        {
          std::ostringstream ss;
          ss << '(' << key.atom->description( false ) << ";id="
             << key.atom->getUniqueID().value << ";temp=" << key.temp << ')';
          return ss.str();
        }
      protected:
        ShPtr actualCreate( const Key& key ) const override
        {
          const auto& atom = *key.atom;
          if ( atom.isComposite() )
            return createMixture( atom, key.temp );
          if ( key.def )
            return createFromDefinition( *key.def, key.temp );
          std::array<double,nCurves> values;
          values[iAbs] = atom.captureXS().dbl()*std::sqrt( kRefEkin );
          values[iRe] = atom.coherentScatLen();
          values[iIm] = AtomUtils::const_xssqrte2imscatlen*values[iAbs];
          values[iInc] = atom.incoherentXS().dbl();
          return createConstant( key.temp, values );
        }
      };
    }
  }
}

NC::shared_obj<const NC::AtomData::EnergyDependencyData>
NC::AtomData::createEnergyDependencyData( Temperature temp ) const
{
  temp.validate();
  static AtomCurves::CurveFactory factory;
  return factory.create( { this, m_energyDependencyDefinitionData.get(), temp } );
}

NC::Temperature NCAC::temperature( const Data& data )
{
  return data.temperature;
}

NCAC::CurvePtr NCAC::cohScatLenReal( const Data& data )
{
  return data.re;
}

NCAC::CurvePtr NCAC::cohScatLenImag( const Data& data )
{
  return data.im;
}

NCAC::CurvePtr NCAC::incohXS( const Data& data )
{
  return data.inc;
}

NCAC::CurvePtr NCAC::captureXSTimesSqrtE( const Data& data )
{
  return data.abs;
}
