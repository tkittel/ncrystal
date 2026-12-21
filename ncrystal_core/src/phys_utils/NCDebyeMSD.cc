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

#include "NCrystal/internal/phys_utils/NCDebyeMSD.hh"
#include "NCrystal/internal/utils/NCMath.hh"
#include "NCrystal/internal/utils/NCRomberg.hh"

namespace NC = NCrystal;

double NC::debyeIsotropicMSD( DebyeTemperature dt, Temperature t, AtomMass am )
{
  dt.validate();
  //Don't do this since we want to allow t=0: t.validate();
  am.validate();
  nc_assert_always(dt.get()>0.0&&dt.get()<1e5);
  nc_assert_always(t.get()>=0.0&&t.get()<=Temperature::allowed_range.second);
  nc_assert_always(am.get()>=1.007&&am.get()<500);
  return calcDebyeMSDScale( dt, am )*calcDebyeMSDShape(t.get()/dt.get());
}

double NC::calcDebyeMSDScale( DebyeTemperature dt, AtomMass am )
{
  dt.validate();
  am.validate();
  nc_assert_always(dt.get()>0.0);
  nc_assert_always(am.get()>=1.007&&am.get()<500);
  const double kk = 3.0*constant_hbar*constant_hbar*constant_c*constant_c / ( constant_dalton2eVc2*constant_boltzmann );
  return kk/(am.get()*dt.get());
}

namespace NCRYSTAL_NAMESPACE {
  class DebyeMSDShapeIntegral : public Romberg {
  public:
    //Integrate function f(x)=x/(exp(x)-1)
    DebyeMSDShapeIntegral() {}
    virtual ~DebyeMSDShapeIntegral() {}
    virtual double evalFunc(double x) const {
      if (ncabs(x)<1e-4) {
        //evaluate via Taylor expansion for numerical stability
        double x2=x*x;
        return 1-x*0.5+x2*0.08333333333333333333333333333333-x2*x2*0.00138888888888888888888888888888888889;
      }
      //The function x/(exp(x)-1) (x not near 0 of course!). Implemented so we
      //do not trigger  FE_OVERFLOW for large x during 1/expm1(x) = 1/inf = 0
      if ( x <= 700 ) {
        const double em1 = std::expm1(x);
        nc_assert(em1!=0.0);
        return x/em1;
      } else {
        //x/(exp(x)-1) = x*exp(-x)/(1-exp(-x)) But exp-log the expression to
        //avoid being 0 when exp(-x) is 0 between ~708 and ~750.
        return ( x > 760 ? 0.0 : std::exp(-x+std::log(-x/std::expm1(-x))) );
       }
    }
    virtual bool accept(unsigned lvl, double prev_estimate, double estimate,double,double) const
    {
      return lvl>11 || (lvl > 7 && ncabs(estimate-prev_estimate)<1e-10);
    }
  };
}

double NC::calcDebyeMSDShape( double x )
{
  nc_assert_always(x>=0.0);
  if (x<1e-50)
    return 0.25;
  DebyeMSDShapeIntegral integral;
  return 0.25 + x * x * integral.integrate( 0.0, 1.0 / x );
}

NC::DebyeTemperature NC::debyeTempFromIsotropicMSD( double msd, Temperature t, AtomMass am )
{
  //For stability and efficiency, first perform a brute-force search of limits
  //before unleashing the generic root finding algorithm.

  auto calcMSD = [&t,&am](double debye_temp) { return debyeIsotropicMSD(DebyeTemperature{debye_temp},t,am); };
  double dt_low(200.0), dt_high(300.0);
  while ( calcMSD(dt_low) <= msd ) {
    dt_high = dt_low;
    dt_low /= 1.5;
    if (dt_low < 1e-6)
      NCRYSTAL_THROW(CalcError,"Can not determine Debye temperature from isotropic MSD (too loosely bound atoms?)");
  }
  while ( calcMSD(dt_high) >= msd ) {
    dt_low = dt_high;
    dt_high *= 1.5;
    if (dt_low > 0.999e6)
      NCRYSTAL_THROW(CalcError,"Can not determine Debye temperature from isotropic MSD (too tightly bound atoms?)");
  }

  return DebyeTemperature { findRoot2( [&calcMSD,msd](double dt) { return calcMSD(dt)-msd; }, dt_low,dt_high,1e-7) };
}

namespace NCRYSTAL_NAMESPACE {
  namespace {
    double debyeHeatCapacityAtY( double y )
    {
      //Cv/k=(9/y^3)*integral_0^y{x^4*e^x/(e^x-1)^2}dx with y=TDebye/T. For
      //small y the series 3*(1-y^2/20+y^4/560) is exact to double precision.
      //The integrand decays as x^4*exp(-x), so beyond x=60 it is below 1e-19
      //of the full integral, 4*pi^4/15. Below that it is integrated in unit
      //pieces, since it peaks at x~4:
      nc_assert( y > 0.0 );
      if ( y < 1e-3 ) {
        const double y2 = y * y;
        return 3.0 * ( 1.0 - y2 / 20.0 + y2 * y2 / 560.0 );
      }
      if ( y >= 60.0 )
        return 9.0 / nccube( y ) * ( 4.0 * kPiSq * kPiSq / 15.0 );
      auto f = []( double x )
      {
        //x^4*e^x/(e^x-1)^2 = (x^2/(1-e^-x))^2*e^-x, which is ~x^2 at x->0:
        if ( !( x > 0.0 ) )
          return 0.0;
        return ncsquare( x * x / -stable_expm1( -x ) ) * stable_exp( -x );
      };
      StableSum sum;
      const unsigned npieces = static_cast<unsigned>( std::ceil( y ) );
      for ( unsigned i = 0; i < npieces; ++i )
        sum.add( integrateRomberg17( f, static_cast<double>( i ),
                                     ncmin( i + 1.0, y ) ) );
      return 9.0 * sum.sum() / nccube( y );
    }
  }
}

double NC::debyeHeatCapacity( DebyeTemperature dt, Temperature t )
{
  dt.validate();
  if ( t.dbl() == 0.0 )
    return 0.0;//allowed here, unlike in Temperature::validate
  t.validate();
  return debyeHeatCapacityAtY( dt.dbl() / t.dbl() );
}

NC::DebyeTemperature NC::debyeTempFromHeatCapacity( double cv, Temperature t )
{
  if ( !( cv > 0.0 && cv < 3.0 ) )
    NCRYSTAL_THROW2(BadInput,"Invalid heat capacity value: "<<fmt(cv)
                    <<" (must be in the open interval (0,3)).");
  t.validate();
  //Cv decreases with y=TDebye/T, so bracket the root in log(y) before root
  //finding there (giving a relative precision in TDebye):
  auto f = [cv]( double logy ) { return debyeHeatCapacityAtY( std::exp( logy ) ) - cv; };
  double lo( 0.0 ), hi( 1.0 );
  while ( !( f( lo ) > 0.0 ) ) {
    hi = lo;
    lo -= 2.0;
  }
  while ( !( f( hi ) < 0.0 ) ) {
    lo = hi;
    hi += 2.0;
  }
  return DebyeTemperature{ DoValidate,
                           t.dbl() * std::exp( findRoot2( f, lo, hi, 1e-13 ) ) };
}
