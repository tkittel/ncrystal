////////////////////////////////////////////////////////////////////////////////
//                                                                            //
//  This file is part of NCrystal (see https://mctools.github.io/ncrystal/)   //
//                                                                            //
//  Copyright 2015-2025 NCrystal developers                                   //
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

#include "NCrystal/internal/extn_utils/NCExtnBC2025.hh"
#include "NCrystal/internal/utils/NCFMA.hh"

namespace NCBC2025 = NCrystal::Extn::BC2025;

////////////////////////////////////////////////////////////////////////////////
////////////////////////////////////////////////////////////////////////////////
///                         BC2025 Standard Recipes                          ///
///     Precision guarantee for x<1000: Error less than 1e-3*min(y,1-y)      ///
///        Reference: T. Kittelmann 2025 (publication in preparation)        ///
////////////////////////////////////////////////////////////////////////////////
////////////////////////////////////////////////////////////////////////////////

double NCBC2025::y_primary( double x, double sintheta )
{
  double y0;
  if ( x < 0.1 ) {
    //Horner's method with ncfma for reproducibility:
    y0 = 0.19;
    y0 = ncfma( -x, y0, 0.364 );
    y0 = ncfma( -x, y0, 0.593 );
    y0 = ncfma( -x, y0, 0.8204 );
    y0 = ncfma( -x, y0, 0.94285714 );
    y0 = ncfma( -x, y0, 1.0 );
  } else {
    if ( x > 1e3 )
      return y_primary(1e3,sintheta)*std::sqrt(1e3/x);
    const double xs = std::sqrt(x);
    const double xp = (xs-1.0)/(xs+1.0);
    //Horner's method with ncfma for reproducibility:
    y0 = 0.357611;
    y0 = ncfma( -xp, y0, 0.49125 );
    y0 = ncfma( xp, y0, 1.1031 );
    y0 = ncfma( -xp, y0, 1.62083 );
    y0 = ncfma( xp, y0, 1.40451 );
    y0 = ncfma( -xp, y0, 2.19459 );
    y0 = ncfma( xp, y0, 1.08506 );
    y0 = ncfma( -xp, y0, 1.73562 );
    y0 = ncfma( xp, y0, 0.62625 );
    y0 = ncfma( -xp, y0, 1.10097 );
    y0 = ncfma( xp, y0, 0.182006 );
    y0 = ncfma( -xp, y0, 0.93036 );
    y0 = ncfma( -xp, y0, 0.518212 );
  }
  const double s = std::sqrt(sintheta);
  const double u = x*s;
  double ydelta;
  if ( u < 0.1 ) {
    //Horner's method with ncfma for reproducibility:
    double p_ydelta = 4.18;
    p_ydelta = ncfma( -u, p_ydelta, 2.37 );
    p_ydelta = ncfma( -u, p_ydelta, 1.187 );
    p_ydelta = ncfma( -u, p_ydelta, 0.41021645 );
    ydelta = u*u*p_ydelta;
  } else {
    const double us = std::sqrt(u);
    const double up = (us-1.0)/(us+1.0);
    //Horner's method with ncfma for reproducibility:
    ydelta = 0.6046;
    ydelta = ncfma( -up, ydelta, 1.952 );
    ydelta = ncfma( -up, ydelta, 1.155 );
    ydelta = ncfma( up, ydelta, 2.116 );
    ydelta = ncfma( -up, ydelta, 2.096 );
    ydelta = ncfma( up, ydelta, 1.168 );
    ydelta = ncfma( -up, ydelta, 1.402 );
    ydelta = ncfma( up, ydelta, 0.5248 );
    ydelta = ncfma( -up, ydelta, 0.5482 );
    ydelta = ncfma( up, ydelta, 0.2099 );
    ydelta = ncfma( -up, ydelta, 0.1166 );
    ydelta = ncfma( up, ydelta, 0.05508 );
  }
  return y0 + sintheta*s*ydelta;
}

double NCBC2025::y_scndgauss( double x, double sintheta )
{
  double y0;
  if ( x < 0.1 ) {
    //Horner's method with ncfma for reproducibility:
    y0 = 0.22;
    y0 = ncfma( -x, y0, 0.409 );
    y0 = ncfma( -x, y0, 0.667 );
    y0 = ncfma( -x, y0, 0.9238 );
    y0 = ncfma( -x, y0, 1.0606602 );
    y0 = ncfma( -x, y0, 1.0 );
  } else {
    //fixme: Consider the reproducible stable_exp/stable_expm1 (and log1p/pow
    //equivalents) here once the extinction work is finished and benchmarks are
    //meaningful (std:: versions currently used for speed, like in NCElIncXS.cc).
    if ( x > 1e3 )
      return y_scndgauss(1e3,sintheta)*std::pow(x*1e-3,-0.933);
    const double xs = std::sqrt(x);
    const double xp = (xs-1.0)/(xs+1.0);
    //Horner's method with ncfma for reproducibility:
    y0 = 0.4353142;
    y0 = ncfma( -xp, y0, 1.037121 );
    y0 = ncfma( xp, y0, 0.4993548 );
    y0 = ncfma( -xp, y0, 2.988445 );
    y0 = ncfma( -xp, y0, 0.9771599 );
    y0 = ncfma( xp, y0, 3.273034 );
    y0 = ncfma( -xp, y0, 2.171852 );
    y0 = ncfma( xp, y0, 1.886916 );
    y0 = ncfma( -xp, y0, 1.880246 );
    y0 = ncfma( xp, y0, 0.7641972 );
    y0 = ncfma( -xp, y0, 1.288282 );
    y0 = ncfma( xp, y0, 0.2401003 );
    y0 = ncfma( -xp, y0, 1.038687 );
    y0 = ncfma( -xp, y0, 0.4588909 );
  }
  const double s = std::sqrt(sintheta);
  const double u = x*s;
  double ydelta;
  if ( u < 0.1 ) {
    //Horner's method with ncfma for reproducibility:
    double p_ydelta = 4.68;
    p_ydelta = ncfma( -u, p_ydelta, 2.66 );
    p_ydelta = ncfma( -u, p_ydelta, 1.333 );
    p_ydelta = ncfma( -u, p_ydelta, 0.46188022 );
    ydelta = u*u*p_ydelta;
  } else {
    const double us = std::sqrt(u);
    const double up = (us-1.0)/(us+1.0);
    //Horner's method with ncfma for reproducibility:
    ydelta = 0.8661981;
    ydelta = ncfma( -up, ydelta, 2.3120683 );
    ydelta = ncfma( -up, ydelta, 0.74297172 );
    ydelta = ncfma( up, ydelta, 2.8090858 );
    ydelta = ncfma( -up, ydelta, 1.9976424 );
    ydelta = ncfma( up, ydelta, 1.5419561 );
    ydelta = ncfma( -up, ydelta, 1.4812474 );
    ydelta = ncfma( up, ydelta, 0.61744404 );
    ydelta = ncfma( -up, ydelta, 0.61857545 );
    ydelta = ncfma( up, ydelta, 0.240705 );
    ydelta = ncfma( -up, ydelta, 0.13177896 );
    ydelta = ncfma( up, ydelta, 0.062289443 );
  }
  return y0 + sintheta*s*ydelta;
}

double NCBC2025::y_scndlorentz( double x, double sintheta )
{
  double y0;
  if ( x < 0.1 ) {
    //Horner's method with ncfma for reproducibility:
    y0 = 0.55;
    y0 = ncfma( -x, y0, 0.79 );
    y0 = ncfma( -x, y0, 0.988 );
    y0 = ncfma( -x, y0, 1.0667 );
    y0 = ncfma( -x, y0, 1.0 );
    y0 = ncfma( -x, y0, 1.0 );
  } else {
    if ( x > 1e3 )
      return y_scndlorentz(1e3,sintheta)*std::sqrt(1e3/x);
    const double xs = std::sqrt(x);
    const double xp = (xs-1.0)/(xs+1.0);
    //Horner's method with ncfma for reproducibility:
    y0 = 0.1507;
    y0 = ncfma( -xp, y0, 0.30078 );
    y0 = ncfma( xp, y0, 0.28313 );
    y0 = ncfma( -xp, y0, 0.91361 );
    y0 = ncfma( -xp, y0, 0.030142 );
    y0 = ncfma( xp, y0, 1.0872 );
    y0 = ncfma( -xp, y0, 0.47199 );
    y0 = ncfma( xp, y0, 0.67623 );
    y0 = ncfma( -xp, y0, 0.65124 );
    y0 = ncfma( xp, y0, 0.16806 );
    y0 = ncfma( -xp, y0, 0.84182 );
    y0 = ncfma( -xp, y0, 0.53379 );
  }
  const double s = std::sqrt(sintheta);
  const double u = x*s;
  double ydelta;
  if ( u < 0.1 ) {
    //Horner's method with ncfma for reproducibility:
    double p_ydelta = 11.9;
    p_ydelta = ncfma( -u, p_ydelta, 5.14 );
    p_ydelta = ncfma( -u, p_ydelta, 1.9753 );
    p_ydelta = ncfma( -u, p_ydelta, 0.53333333 );
    ydelta = u*u*p_ydelta;
  } else {
    const double us = std::sqrt(u);
    const double up = (us-1.0)/(us+1.0);
    //Horner's method with ncfma for reproducibility:
    ydelta = 0.33707;
    ydelta = ncfma( -up, ydelta, 0.708855 );
    ydelta = ncfma( up, ydelta, 0.0162501 );
    ydelta = ncfma( -up, ydelta, 0.894662 );
    ydelta = ncfma( -up, ydelta, 0.32195 );
    ydelta = ncfma( up, ydelta, 0.504516 );
    ydelta = ncfma( -up, ydelta, 0.266342 );
    ydelta = ncfma( up, ydelta, 0.191581 );
    ydelta = ncfma( -up, ydelta, 0.0863117 );
    ydelta = ncfma( up, ydelta, 0.0514714 );
  }
  return y0 + sintheta*s*ydelta;
}

double NCBC2025::y_scndfresnel( double x, double sintheta )
{
  double y0;
  if ( x < 0.1 ) {
    //Horner's method with ncfma for reproducibility:
    y0 = 0.21;
    y0 = ncfma( -x, y0, 0.394 );
    y0 = ncfma( -x, y0, 0.639 );
    y0 = ncfma( -x, y0, 0.88 );
    y0 = ncfma( -x, y0, 1.0 );
    y0 = ncfma( -x, y0, 1.0 );
  } else {
    if ( x > 1e3 )
      return y_scndfresnel(1e3,sintheta)*std::sqrt(1e3/x);
    const double xs = std::sqrt(x);
    const double xp = (xs-1.0)/(xs+1.0);
    //Horner's method with ncfma for reproducibility:
    y0 = 0.313436;
    y0 = ncfma( -xp, y0, 0.426279 );
    y0 = ncfma( xp, y0, 1.0054 );
    y0 = ncfma( -xp, y0, 1.46841 );
    y0 = ncfma( xp, y0, 1.34721 );
    y0 = ncfma( -xp, y0, 2.10882 );
    y0 = ncfma( xp, y0, 1.09976 );
    y0 = ncfma( -xp, y0, 1.78522 );
    y0 = ncfma( xp, y0, 0.672931 );
    y0 = ncfma( -xp, y0, 1.18222 );
    y0 = ncfma( xp, y0, 0.235067 );
    y0 = ncfma( -xp, y0, 0.963692 );
    y0 = ncfma( -xp, y0, 0.493354 );
  }
  const double s = std::sqrt(sintheta);
  const double u = x*s;
  double ydelta;
  if ( u < 0.1 ) {
    //Horner's method with ncfma for reproducibility:
    double p_ydelta = 4.52;
    p_ydelta = ncfma( -u, p_ydelta, 2.56 );
    p_ydelta = ncfma( -u, p_ydelta, 1.278 );
    p_ydelta = ncfma( -u, p_ydelta, 0.44 );
    ydelta = u*u*p_ydelta;
  } else {
    const double us = std::sqrt(u);
    const double up = (us-1.0)/(us+1.0);
    //Horner's method with ncfma for reproducibility:
    ydelta = 0.599956;
    ydelta = ncfma( -up, ydelta, 1.80505 );
    ydelta = ncfma( -up, ydelta, 0.877761 );
    ydelta = ncfma( up, ydelta, 2.18561 );
    ydelta = ncfma( -up, ydelta, 1.95436 );
    ydelta = ncfma( up, ydelta, 1.28278 );
    ydelta = ncfma( -up, ydelta, 1.42753 );
    ydelta = ncfma( up, ydelta, 0.584531 );
    ydelta = ncfma( -up, ydelta, 0.578753 );
    ydelta = ncfma( up, ydelta, 0.233343 );
    ydelta = ncfma( -up, ydelta, 0.12063 );
    ydelta = ncfma( up, ydelta, 0.05839 );
  }
  return y0 + sintheta*s*ydelta;
}


////////////////////////////////////////////////////////////////////////////////
////////////////////////////////////////////////////////////////////////////////
///                          BC2025 Luxury Recipes                           ///
///     Precision guarantee for x<1000: Error less than 1e-6*min(y,1-y)      ///
///        Reference: T. Kittelmann 2025 (publication in preparation)        ///
////////////////////////////////////////////////////////////////////////////////
////////////////////////////////////////////////////////////////////////////////

double NCBC2025::y_primary_lux( double x, double sintheta )
{
  double y0;
  if ( x < 0.02 ) {
    //Horner's method with ncfma for reproducibility:
    y0 = 0.19428532960037;
    y0 = ncfma( -x, y0, 0.36445371604802 );
    y0 = ncfma( -x, y0, 0.59332136724729 );
    y0 = ncfma( -x, y0, 0.8204329004329 );
    y0 = ncfma( -x, y0, 0.94285714285714 );
    y0 = ncfma( -x, y0, 1.0 );
  } else {
    if ( x > 1e3 )
      return y_primary_lux(1e3,sintheta)*std::sqrt(1e3/x);
    const double xs = std::sqrt(x);
    const double xp = (xs-1.0)/(xs+1.0);
    //Horner's method with ncfma for reproducibility:
    y0 = 860.4745834869;
    y0 = ncfma( -xp, y0, 647.8950238727 );
    y0 = ncfma( xp, y0, 5724.961892345 );
    y0 = ncfma( -xp, y0, 3975.170684325 );
    y0 = ncfma( xp, y0, 17311.15064191 );
    y0 = ncfma( -xp, y0, 10877.45934053 );
    y0 = ncfma( xp, y0, 31492.96870494 );
    y0 = ncfma( -xp, y0, 17532.51527802 );
    y0 = ncfma( xp, y0, 38415.15440831 );
    y0 = ncfma( -xp, y0, 18520.07264798 );
    y0 = ncfma( xp, y0, 33107.13743136 );
    y0 = ncfma( -xp, y0, 13504.21392907 );
    y0 = ncfma( xp, y0, 20670.35083956 );
    y0 = ncfma( -xp, y0, 6988.557590101 );
    y0 = ncfma( xp, y0, 9418.786974417 );
    y0 = ncfma( -xp, y0, 2617.91188764 );
    y0 = ncfma( xp, y0, 3106.364394659 );
    y0 = ncfma( -xp, y0, 736.1717109119 );
    y0 = ncfma( xp, y0, 720.5710673832 );
    y0 = ncfma( -xp, y0, 174.6473769273 );
    y0 = ncfma( xp, y0, 110.6857924368 );
    y0 = ncfma( -xp, y0, 45.03938805729 );
    y0 = ncfma( xp, y0, 10.87410353778 );
    y0 = ncfma( -xp, y0, 14.55391219715 );
    y0 = ncfma( xp, y0, 1.818212320215 );
    y0 = ncfma( -xp, y0, 5.318659095481 );
    y0 = ncfma( xp, y0, 1.140630599466 );
    y0 = ncfma( -xp, y0, 2.206331176315 );
    y0 = ncfma( xp, y0, 0.6439499617823 );
    y0 = ncfma( -xp, y0, 1.1362742358 );
    y0 = ncfma( xp, y0, 0.1838441456426 );
    y0 = ncfma( -xp, y0, 0.9312354258708 );
    y0 = ncfma( -xp, y0, 0.5181739142759 );
  }
  const double s = std::sqrt(sintheta);
  const double u = x*s;
  double ydelta;
  if ( u < 0.02 ) {
    //Horner's method with ncfma for reproducibility:
    double p_ydelta = 4.1771345864079;
    p_ydelta = ncfma( -u, p_ydelta, 2.3689491543122 );
    p_ydelta = ncfma( -u, p_ydelta, 1.1866427344946 );
    p_ydelta = ncfma( -u, p_ydelta, 0.41021645021645 );
    ydelta = ( u*u*p_ydelta );
  } else {
    const double us = std::sqrt(u);
    const double up = (us-1.0)/(us+1.0);
    //Horner's method with ncfma for reproducibility:
    ydelta = 2978.804894556;
    ydelta = ncfma( -up, ydelta, 7568.031380324 );
    ydelta = ncfma( up, ydelta, 8466.342245127 );
    ydelta = ncfma( -up, ydelta, 34308.55921383 );
    ydelta = ncfma( up, ydelta, 4826.668786858 );
    ydelta = ncfma( -up, ydelta, 70438.23189688 );
    ydelta = ncfma( -up, ydelta, 12774.94362795 );
    ydelta = ncfma( up, ydelta, 86612.37915478 );
    ydelta = ncfma( -up, ydelta, 29047.97910648 );
    ydelta = ncfma( up, ydelta, 71039.43814205 );
    ydelta = ncfma( -up, ydelta, 29716.04901001 );
    ydelta = ncfma( up, ydelta, 40926.64492568 );
    ydelta = ncfma( -up, ydelta, 18939.97089727 );
    ydelta = ncfma( up, ydelta, 16955.1507836 );
    ydelta = ncfma( -up, ydelta, 8223.815227808 );
    ydelta = ncfma( up, ydelta, 5066.801335663 );
    ydelta = ncfma( -up, ydelta, 2533.754063934 );
    ydelta = ncfma( up, ydelta, 1071.234226007 );
    ydelta = ncfma( -up, ydelta, 576.5632688968 );
    ydelta = ncfma( up, ydelta, 151.8892352219 );
    ydelta = ncfma( -up, ydelta, 107.3363063748 );
    ydelta = ncfma( up, ydelta, 13.57802643233 );
    ydelta = ncfma( -up, ydelta, 21.02643609634 );
    ydelta = ncfma( up, ydelta, 1.67846357379 );
    ydelta = ncfma( -up, ydelta, 5.560154682465 );
    ydelta = ncfma( up, ydelta, 0.9343233427577 );
    ydelta = ncfma( -up, ydelta, 1.827528591995 );
    ydelta = ncfma( up, ydelta, 0.5029926535087 );
    ydelta = ncfma( -up, ydelta, 0.5753610003144 );
    ydelta = ncfma( up, ydelta, 0.2094959893224 );
    ydelta = ncfma( -up, ydelta, 0.1171543796275 );
    ydelta = ncfma( up, ydelta, 0.05508580666571 );
  }
  return y0 + sintheta*s*ydelta;
}

double NCBC2025::y_scndgauss_lux( double x, double sintheta )
{
  double y0;
  if ( x < 0.02 ) {
    //Horner's method with ncfma for reproducibility:
    y0 = 0.21773242158073;
    y0 = ncfma( -x, y0, 0.40888100159996 );
    y0 = ncfma( -x, y0, 0.66666666666667 );
    y0 = ncfma( -x, y0, 0.9237604307034 );
    y0 = ncfma( -x, y0, 1.0606601717798 );
    y0 = ncfma( -x, y0, 1.0 );
  } else {
    if ( x > 1e3 )
      return y_scndgauss_lux(1e3,sintheta)*std::pow(x*1e-3,-0.933);
    const double xs = std::sqrt(x);
    const double xp = (xs-1.0)/(xs+1.0);
    //Horner's method with ncfma for reproducibility:
    y0 = 9.8564365005;
    y0 = ncfma( -xp, y0, 11.715653334 );
    y0 = ncfma( xp, y0, 58.698294202 );
    y0 = ncfma( -xp, y0, 69.52062555 );
    y0 = ncfma( xp, y0, 159.14627416 );
    y0 = ncfma( -xp, y0, 184.61968604 );
    y0 = ncfma( xp, y0, 262.9383083 );
    y0 = ncfma( -xp, y0, 290.35481016 );
    y0 = ncfma( xp, y0, 299.83692304 );
    y0 = ncfma( -xp, y0, 301.23376255 );
    y0 = ncfma( xp, y0, 254.04407166 );
    y0 = ncfma( -xp, y0, 216.74542662 );
    y0 = ncfma( xp, y0, 168.29068816 );
    y0 = ncfma( -xp, y0, 109.93053034 );
    y0 = ncfma( xp, y0, 90.529504717 );
    y0 = ncfma( -xp, y0, 38.282141999 );
    y0 = ncfma( xp, y0, 40.844896412 );
    y0 = ncfma( -xp, y0, 7.6979330841 );
    y0 = ncfma( xp, y0, 16.109953924 );
    y0 = ncfma( xp, y0, 0.42409952962 );
    y0 = ncfma( -xp, y0, 6.0101020414 );
    y0 = ncfma( xp, y0, 1.1858452452 );
    y0 = ncfma( -xp, y0, 2.4573554347 );
    y0 = ncfma( xp, y0, 0.65964335645 );
    y0 = ncfma( -xp, y0, 1.3320564936 );
    y0 = ncfma( xp, y0, 0.23347432787 );
    y0 = ncfma( -xp, y0, 1.0398885672 );
    y0 = ncfma( -xp, y0, 0.45898433395 );
  }
  const double s = std::sqrt(sintheta);
  const double u = x*s;
  double ydelta;
  if ( u < 0.02 ) {
    //Horner's method with ncfma for reproducibility:
    double p_ydelta = 4.6812470639856;
    p_ydelta = ncfma( -u, p_ydelta, 2.6577265103997 );
    p_ydelta = ncfma( -u, p_ydelta, 1.3333333333333 );
    p_ydelta = ncfma( -u, p_ydelta, 0.4618802153517 );
    ydelta = ( u*u*p_ydelta );
  } else {
    const double us = std::sqrt(u);
    const double up = (us-1.0)/(us+1.0);
    //Horner's method with ncfma for reproducibility:
    ydelta = 13.18049019718;
    ydelta = ncfma( -up, ydelta, 32.28090591464 );
    ydelta = ncfma( up, ydelta, 30.66189892098 );
    ydelta = ncfma( -up, ydelta, 125.8054728166 );
    ydelta = ncfma( up, ydelta, 10.56142327328 );
    ydelta = ncfma( -up, ydelta, 222.4411069882 );
    ydelta = ncfma( -up, ydelta, 41.13149813131 );
    ydelta = ncfma( up, ydelta, 238.6100261469 );
    ydelta = ncfma( -up, ydelta, 68.31348886279 );
    ydelta = ncfma( up, ydelta, 176.313696784 );
    ydelta = ncfma( -up, ydelta, 52.38175330609 );
    ydelta = ncfma( up, ydelta, 97.49162419575 );
    ydelta = ncfma( -up, ydelta, 23.12266235959 );
    ydelta = ncfma( up, ydelta, 43.26855122074 );
    ydelta = ncfma( -up, ydelta, 5.177873225504 );
    ydelta = ncfma( up, ydelta, 16.52467895771 );
    ydelta = ncfma( up, ydelta, 0.4786858467243 );
    ydelta = ncfma( -up, ydelta, 5.846171066704 );
    ydelta = ncfma( up, ydelta, 0.97288478567 );
    ydelta = ncfma( -up, ydelta, 2.036463256552 );
    ydelta = ncfma( up, ydelta, 0.5420212226156 );
    ydelta = ncfma( -up, ydelta, 0.6589627718965 );
    ydelta = ncfma( up, ydelta, 0.236741722263 );
    ydelta = ncfma( -up, ydelta, 0.1328158690775 );
    ydelta = ncfma( up, ydelta, 0.06224953019339 );
  }
  return y0 + sintheta*s*ydelta;
}

double NCBC2025::y_scndlorentz_lux( double x, double sintheta )
{
  double y0;
  if ( x < 0.02 ) {
    //Horner's method with ncfma for reproducibility:
    y0 = 0.55308641975309;
    y0 = ncfma( -x, y0, 0.79012345679012 );
    y0 = ncfma( -x, y0, 0.98765432098765 );
    y0 = ncfma( -x, y0, 1.0666666666667 );
    y0 = ncfma( -x, y0, 1.0 );
    y0 = ncfma( -x, y0, 1.0 );
  } else {
    if ( x > 1e3 )
      return y_scndlorentz_lux(1e3,sintheta)*std::sqrt(1e3/x);
    const double xs = std::sqrt(x);
    const double xp = (xs-1.0)/(xs+1.0);
    //Horner's method with ncfma for reproducibility:
    y0 = 1.800708025;
    y0 = ncfma( -xp, y0, 1.14907036 );
    y0 = ncfma( xp, y0, 10.86478452 );
    y0 = ncfma( -xp, y0, 6.299367185 );
    y0 = ncfma( xp, y0, 29.65815201 );
    y0 = ncfma( -xp, y0, 15.19814842 );
    y0 = ncfma( xp, y0, 48.71558791 );
    y0 = ncfma( -xp, y0, 21.30361545 );
    y0 = ncfma( xp, y0, 54.09291652 );
    y0 = ncfma( -xp, y0, 19.31504654 );
    y0 = ncfma( xp, y0, 43.38620265 );
    y0 = ncfma( -xp, y0, 11.99710274 );
    y0 = ncfma( xp, y0, 26.43349543 );
    y0 = ncfma( -xp, y0, 5.399270166 );
    y0 = ncfma( xp, y0, 12.91149187 );
    y0 = ncfma( -xp, y0, 2.034470992 );
    y0 = ncfma( xp, y0, 5.438402926 );
    y0 = ncfma( -xp, y0, 0.942873933 );
    y0 = ncfma( xp, y0, 2.153895064 );
    y0 = ncfma( -xp, y0, 0.7066833263 );
    y0 = ncfma( xp, y0, 0.818932607 );
    y0 = ncfma( -xp, y0, 0.6797417272 );
    y0 = ncfma( xp, y0, 0.1770013802 );
    y0 = ncfma( -xp, y0, 0.8429114501 );
    y0 = ncfma( -xp, y0, 0.5336441259 );
  }
  const double s = std::sqrt(sintheta);
  const double u = x*s;
  double ydelta;
  if ( u < 0.02 ) {
    //Horner's method with ncfma for reproducibility:
    double p_ydelta = 11.891358024691;
    p_ydelta = ncfma( -u, p_ydelta, 5.1358024691358 );
    p_ydelta = ncfma( -u, p_ydelta, 1.9753086419753 );
    p_ydelta = ncfma( -u, p_ydelta, 0.53333333333333 );
    ydelta = ( u*u*p_ydelta );
  } else {
    const double us = std::sqrt(u);
    const double up = (us-1.0)/(us+1.0);
    //Horner's method with ncfma for reproducibility:
    ydelta = 5.137685796;
    ydelta = ncfma( -up, ydelta, 10.92280777 );
    ydelta = ncfma( up, ydelta, 14.48078074 );
    ydelta = ncfma( -up, ydelta, 42.64462669 );
    ydelta = ncfma( up, ydelta, 14.4309282 );
    ydelta = ncfma( -up, ydelta, 75.52806893 );
    ydelta = ncfma( up, ydelta, 2.53170678 );
    ydelta = ncfma( -up, ydelta, 81.0118243 );
    ydelta = ncfma( -up, ydelta, 7.43970856 );
    ydelta = ncfma( up, ydelta, 59.63989821 );
    ydelta = ncfma( -up, ydelta, 8.241956394 );
    ydelta = ncfma( up, ydelta, 32.73916116 );
    ydelta = ncfma( -up, ydelta, 4.719780698 );
    ydelta = ncfma( up, ydelta, 14.45528159 );
    ydelta = ncfma( -up, ydelta, 2.04851528 );
    ydelta = ncfma( up, ydelta, 5.54608499 );
    ydelta = ncfma( -up, ydelta, 0.9631382051 );
    ydelta = ncfma( up, ydelta, 1.956981119 );
    ydelta = ncfma( -up, ydelta, 0.5502529572 );
    ydelta = ncfma( up, ydelta, 0.6378148804 );
    ydelta = ncfma( -up, ydelta, 0.2899285322 );
    ydelta = ncfma( up, ydelta, 0.199353768 );
    ydelta = ncfma( -up, ydelta, 0.08702046572 );
    ydelta = ncfma( up, ydelta, 0.05157982383 );
  }
  return y0 + sintheta*s*ydelta;
}

double NCBC2025::y_scndfresnel_lux( double x, double sintheta )
{
  double y0;
  if ( x < 0.02 ) {
    //Horner's method with ncfma for reproducibility:
    y0 = 0.2100936347603;
    y0 = ncfma( -x, y0, 0.39352481733434 );
    y0 = ncfma( -x, y0, 0.63915343915344 );
    y0 = ncfma( -x, y0, 0.88 );
    y0 = ncfma( -x, y0, 1.0 );
    y0 = ncfma( -x, y0, 1.0 );
  } else {
    if ( x > 1e3 )
      return y_scndfresnel_lux(1e3,sintheta)*std::sqrt(1e3/x);
    const double xs = std::sqrt(x);
    const double xp = (xs-1.0)/(xs+1.0);
    //Horner's method with ncfma for reproducibility:
    y0 = 1064.555223624;
    y0 = ncfma( -xp, y0, 1249.922350984 );
    y0 = ncfma( xp, y0, 6769.65264411 );
    y0 = ncfma( -xp, y0, 7852.794063735 );
    y0 = ncfma( xp, y0, 19545.17021751 );
    y0 = ncfma( -xp, y0, 22166.48507268 );
    y0 = ncfma( xp, y0, 33994.95728469 );
    y0 = ncfma( -xp, y0, 37198.46755365 );
    y0 = ncfma( xp, y0, 39805.34287439 );
    y0 = ncfma( -xp, y0, 41377.0976758 );
    y0 = ncfma( xp, y0, 33154.22980087 );
    y0 = ncfma( -xp, y0, 32202.67098807 );
    y0 = ncfma( xp, y0, 20188.12192804 );
    y0 = ncfma( -xp, y0, 18053.43867394 );
    y0 = ncfma( xp, y0, 9068.355396232 );
    y0 = ncfma( -xp, y0, 7410.986462373 );
    y0 = ncfma( xp, y0, 2982.947865414 );
    y0 = ncfma( -xp, y0, 2257.913301253 );
    y0 = ncfma( xp, y0, 699.0096620504 );
    y0 = ncfma( -xp, y0, 526.4911824684 );
    y0 = ncfma( xp, y0, 110.3774765187 );
    y0 = ncfma( -xp, y0, 103.9329908487 );
    y0 = ncfma( xp, y0, 11.66646771202 );
    y0 = ncfma( -xp, y0, 21.93947896347 );
    y0 = ncfma( xp, y0, 2.15799495722 );
    y0 = ncfma( -xp, y0, 6.190338565047 );
    y0 = ncfma( xp, y0, 1.286159487187 );
    y0 = ncfma( -xp, y0, 2.397392257122 );
    y0 = ncfma( xp, y0, 0.7162749186493 );
    y0 = ncfma( -xp, y0, 1.231775501511 );
    y0 = ncfma( xp, y0, 0.2391707300191 );
    y0 = ncfma( -xp, y0, 0.9650580607045 );
    y0 = ncfma( -xp, y0, 0.4932694837076 );
  }
  const double s = std::sqrt(sintheta);
  const double u = x*s;
  double ydelta;
  if ( u < 0.02 ) {
    //Horner's method with ncfma for reproducibility:
    double p_ydelta = 4.5170131473465;
    p_ydelta = ncfma( -u, p_ydelta, 2.5579113126732 );
    p_ydelta = ncfma( -u, p_ydelta, 1.2783068783069 );
    p_ydelta = ncfma( -u, p_ydelta, 0.44 );
    ydelta = ( u*u*p_ydelta );
  } else {
    const double us = std::sqrt(u);
    const double up = (us-1.0)/(us+1.0);
    //Horner's method with ncfma for reproducibility:
    ydelta = 921.6011306758;
    ydelta = ncfma( -up, ydelta, 3074.520821506 );
    ydelta = ncfma( up, ydelta, 1204.66538604 );
    ydelta = ncfma( -up, ydelta, 13365.12956974 );
    ydelta = ncfma( -up, ydelta, 4932.436511715 );
    ydelta = ncfma( up, ydelta, 26106.24295471 );
    ydelta = ncfma( -up, ydelta, 17135.34812358 );
    ydelta = ncfma( up, ydelta, 30242.49736349 );
    ydelta = ncfma( -up, ydelta, 25123.73631196 );
    ydelta = ncfma( up, ydelta, 23062.69191267 );
    ydelta = ncfma( -up, ydelta, 22313.1140298 );
    ydelta = ncfma( up, ydelta, 12107.00455643 );
    ydelta = ncfma( -up, ydelta, 13334.67031813 );
    ydelta = ncfma( up, ydelta, 4404.594142741 );
    ydelta = ncfma( -up, ydelta, 5627.101189681 );
    ydelta = ncfma( up, ydelta, 1061.000115469 );
    ydelta = ncfma( -up, ydelta, 1733.358492423 );
    ydelta = ncfma( up, ydelta, 135.2115982125 );
    ydelta = ncfma( -up, ydelta, 410.7966508641 );
    ydelta = ncfma( -up, ydelta, 6.233382554383 );
    ydelta = ncfma( up, ydelta, 85.66077650643 );
    ydelta = ncfma( -up, ydelta, 5.12029535262 );
    ydelta = ncfma( up, ydelta, 19.93824999639 );
    ydelta = ncfma( up, ydelta, 0.3468732618105 );
    ydelta = ncfma( -up, ydelta, 5.856571787922 );
    ydelta = ncfma( up, ydelta, 0.9739495091226 );
    ydelta = ncfma( -up, ydelta, 1.966471723613 );
    ydelta = ncfma( up, ydelta, 0.5576924427279 );
    ydelta = ncfma( -up, ydelta, 0.6169197748584 );
    ydelta = ncfma( up, ydelta, 0.2327031821943 );
    ydelta = ncfma( -up, ydelta, 0.1215403942474 );
    ydelta = ncfma( up, ydelta, 0.05839675969497 );
  }
  return y0 + sintheta*s*ydelta;
}
