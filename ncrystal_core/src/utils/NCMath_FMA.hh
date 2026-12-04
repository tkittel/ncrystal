#ifndef NCrystal_Math_FMA_hh
#define NCrystal_Math_FMA_hh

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

#include "NCrystal/internal/utils/NCFMADispatch.hh"
#include "NCrystal/internal/utils/NCMath.hh"

namespace NCRYSTAL_NAMESPACE {
  namespace {

    //Cody-Waite argument reduction constants for splitting x = n*ln(2) + r
    //with |r|<=ln(2)/2: ln2_hi carries only the top ~32 bits of ln(2) (all
    //lower bits exactly 0), so n*ln2_hi is exact for any |n| relevant here,
    //and the two-step fma reduction recovers r to near full double
    //precision even though x and n*ln(2) can be far larger than r itself.
    //ln2_hi is ln(2) truncated to 32 significant bits, ln2_lo the remainder
    //ln(2)-ln2_hi rounded to nearest, and invln2 1/ln(2) rounded to nearest
    //(computed with mpmath):
    constexpr double ln2_hi = 0.6931471803691238;
    constexpr double ln2_lo = 1.9082149292705877e-10;
    constexpr double invln2 = 1.4426950408889634;


    //Taylor expansion of (expm1(x)-x)/x^2, with the terms of expm1_taylor14
    //below (which is expm1(x) = x*(1+x*expm1_taylor14_p2(x))):
    ncforceinline double expm1_taylor14_p2( double x )
    {
      constexpr double c2 = 1.0/2.0;
      constexpr double c3 = 1.0/6.0;
      constexpr double c4 = 1.0/24.0;
      constexpr double c5 = 1.0/120.0;
      constexpr double c6 = 1.0/720.0;
      constexpr double c7 = 1.0/5040.0;
      constexpr double c8 = 1.0/40320.0;
      constexpr double c9 = 1.0/362880.0;
      constexpr double c10 = 1.0/3628800.0;
      constexpr double c11 = 1.0/39916800.0;
      constexpr double c12 = 1.0/479001600.0;
      constexpr double c13 = 1.0/6227020800.0;
      constexpr double c14 = 1.0/87178291200.0;
      //Terms c5..c14 by Estrin's scheme (shorter chain of dependent ncfma),
      //the leading terms by Horner's method (which keeps the accuracy):
      const double x2 = x * x;
      const double x4 = x2 * x2;
      const double a56 = ncfma( x, c6, c5 );
      const double a78 = ncfma( x, c8, c7 );
      const double a910 = ncfma( x, c10, c9 );
      const double a1112 = ncfma( x, c12, c11 );
      const double a1314 = ncfma( x, c14, c13 );
      const double b5 = ncfma( x2, a78, a56 );
      const double b9 = ncfma( x2, a1112, a910 );
      const double r = ncfma( x4 * x4, a1314, ncfma( x4, b9, b5 ) );
      double tmp = ncfma( x, r, c4 );
      tmp = ncfma( x, tmp, c3 );
      return ncfma( x, tmp, c2 );
    }

    //Taylor expansion of expm1(x)=exp(x)-1. Enough terms to be fully accurate
    //for |r|<ln2/2 and using ncfma for max portability.
    NCRYSTAL_FMADISPATCH_ATTR
    double expm1_taylor14( double x )
    {
      constexpr double c1 = 1.0;
      const double tmp = ncfma( x, expm1_taylor14_p2( x ), c1 );
      return x*tmp;
    }

  }

  NCRYSTAL_FMADISPATCH_WINFMA_DECLARE(
    double, stable_expm1,
    ( double x )
  )
  NCRYSTAL_FMADISPATCH_DECLARATOR_C(double,detail_stable_expm1,stable_expm1)
  ( double x )
  {
    NCRYSTAL_FMADISPATCH_WINFMA_FORWARD(stable_expm1,(x));
    // Evaluating expm1(x) by first finding integer n so that
    // x=n*ln2+r and |r|<ln2/2. Then use:
    //
    // exp(x)-1 = exp(n*ln2+r)-1
    //          = exp(r)*exp(n*ln2)-1
    //          = exp(r)*(2**n)-1
    //          = expm1(r)*(2**n) + (2**n-1)
    //
    // Evaluate expm1(r) via Taylor, and 2**n = std::ldexp(1,n).
    //
    // And use special branches for large |x|.

    if ( x >= 709.0 ) {
      //Here n below would reach 1024 (for x >~ 709.44), overflowing the
      //pow2n of the main-path formula even though the result itself can
      //still be finite. Use the exact 2^n*e^r form directly instead; the
      //"-1" of expm1 is relatively ~1e-308 here, far below 1 ulp, so it is
      //simply dropped. The first double whose correctly rounded expm1
      //overflows is (empirically, via mpmath) 709.78271289338397, and
      //returning infinity explicitly there keeps FE_OVERFLOW from being
      //raised under FPE-trapping tests:
      if ( x >= 709.78271289338397 )
        return kInfinity;
      const double n = std::round( x * invln2 );
      double r = ncfma( -n, ln2_hi, x );
      r = ncfma( -n, ln2_lo, r );
      const double exp_r = expm1_taylor14( r ) + 1.0;
      return std::ldexp( exp_r, static_cast<int>(n) );
    }
    if ( x <= -40.0 )
      return -1.0;
    const double n = std::round( x * invln2 );
    double r = ncfma( -n, ln2_hi, x );
    r = ncfma( -n, ln2_lo, r );
    //|r| is now less than ln2/2 ~= 0.34657359028, so ok for 14th order taylor:
    const double expm1_of_r = expm1_taylor14( r );
    //static cast to int is safe since x in (-40,710):
    const double pow2n = std::ldexp( 1.0, static_cast<int>(n) );
    return ncfma( pow2n, expm1_of_r, pow2n - 1.0 );
  }

  //////////////////////////////////////////////////////////////////////////////
  // ncerf/ncerfc. Written from scratch for NCrystal: no third-party erf/erfc
  // implementation was used or consulted. All constants in the generated block
  // are derived with mpmath by the NCDev script gen_ncerf_approx (see there
  // for details; it also simulates the code below in Python). Design:
  //
  //  |x|<1/2     : erf(x) = x*(c0+t*A(t)), t=x^2, c0=2/sqrt(pi) as hi+lo.
  //  1/2<=x<x0   : erfc(x) = exp(-x^2)*c3/(x+c3)*(1+eps(x)), c3~1/sqrt(pi)
  //                (exact asymptote), eps=P9/Q10 a small (<0.19) correction.
  //                exp(-x^2) = 2^-k*exp(r)*exp(c), r exact with |r|<~ln2/2
  //                and c tiny (incl. the rounding error of x*x).
  //  x>=x1 (x0)  : erf=1 (erfc=0), x1/x0 being the first doubles where the
  //                correctly rounded results reach those values.
  //
  // erf(-x)=-erf(x) and erfc(-x)=2-erfc(x). Every multiply-add is an explicit
  // ncfma and no plain product feeds a plain sum, so results are
  // bit-identical on all platforms. Worst errors vs. correctly rounded values
  // (50M points incl. dense windows at all thresholds): 1ULP for erf, 2ULP for
  // erfc (normal results; subnormal erfc results within 1 step).
  //////////////////////////////////////////////////////////////////////////////

  namespace {

    //Generated by the NCDev script gen_ncerf_approx (do not edit):
    constexpr double ncerf_xsplit = 0.5;
    constexpr double ncerf_x1 = 5.9215871957945074;
    constexpr double ncerfc_x0 = 27.226017111108366;
    constexpr double ncerf_c0hi = 1.1283791670955126;
    constexpr double ncerf_c0lo = 1.5335459613165881e-17;
    constexpr double ncerf_c3 = 0.56418958354775628;
    constexpr double ncerf_invc3 = 1.7724538509055161;
    constexpr double ncerf_a0 = -0.37612638903183748;
    constexpr double ncerf_a1 = 0.1128379167095156;
    constexpr double ncerf_a2 = -0.026866170642132821;
    constexpr double ncerf_a3 = 0.0052239775293231074;
    constexpr double ncerf_a4 = -0.00085483118743757275;
    constexpr double ncerf_a5 = 0.00012054033933386649;
    constexpr double ncerf_a6 = -1.4863710204655132e-05;
    constexpr double ncerf_a7 = 1.4910186224329937e-06;
    constexpr double ncerf_p0 = 1.3002143073230382e-10;
    constexpr double ncerf_p1 = 0.6440746816773828;
    constexpr double ncerf_p2 = 1.2281051331750616;
    constexpr double ncerf_p3 = 1.1546262418511806;
    constexpr double ncerf_p4 = 0.68645270162227634;
    constexpr double ncerf_p5 = 0.28031988273418385;
    constexpr double ncerf_p6 = 0.080480474354960585;
    constexpr double ncerf_p7 = 0.015956492710316711;
    constexpr double ncerf_p8 = 0.0020249349889788631;
    constexpr double ncerf_p9 = 0.00013074452334787569;
    constexpr double ncerf_q1 = 3.4593893731651959;
    constexpr double ncerf_q2 = 5.5798104049836343;
    constexpr double ncerf_q3 = 5.5433376021453693;
    constexpr double ncerf_q4 = 3.7707246908040766;
    constexpr double ncerf_q5 = 1.8437666953360679;
    constexpr double ncerf_q6 = 0.66028814813330872;
    constexpr double ncerf_q7 = 0.17238436781955047;
    constexpr double ncerf_q8 = 0.03176078379702342;
    constexpr double ncerf_q9 = 0.0037944768362466832;
    constexpr double ncerf_q10 = 0.00023173863389154285;
    //End of generated block.

    //2^m for -1022<=m<=1023, from its bit pattern:
    ncforceinline double ncerf_pow2( int m )
    {
      const std::uint64_t b = static_cast<std::uint64_t>( m + 1023 ) << 52;
      double r;
      std::memcpy( &r, &b, sizeof(r) );
      return r;
    }

    //erf(x) for |x|<1/2 (monotonic, single final rounding):
    ncforceinline double ncerf_small( double x )
    {
      const double t = x*x;
      double a = ncerf_a7;
      a = ncfma( t, a, ncerf_a6 );
      a = ncfma( t, a, ncerf_a5 );
      a = ncfma( t, a, ncerf_a4 );
      a = ncfma( t, a, ncerf_a3 );
      a = ncfma( t, a, ncerf_a2 );
      a = ncfma( t, a, ncerf_a1 );
      a = ncfma( t, a, ncerf_a0 );
      //x*(c0hi+c0lo+t*A(t)):
      return ncfma( x, ncerf_c0hi, x * ncfma( t, a, ncerf_c0lo ) );
    }

    //For 1/2<=x<x0 returns v and k with erfc(x)=v*2^-k, v in ~[0.01,1]:
    struct ncerf_tail_t { double v; int k; };
    ncforceinline ncerf_tail_t ncerf_tail( double x )
    {
      //exp(-x^2) = 2^-k*(1+T), using x^2=h+l, -x^2 = -k*ln2 + r + c:
      const double h = x*x;
      const double l = ncfma( x, x, -h );
      const int k = static_cast<int>( ncfma( h, invln2, 0.5 ) );
      const double kd = static_cast<double>( k );
      const double r = ncfma( kd, ln2_hi, -h );//exact (k*ln2_hi exact)
      const double c = ncfma( kd, ln2_lo, -l );//|c|<~2e-7
      const double cc = ncfma( 0.5*c, c, c );//expm1(c)
      const double rq = r * expm1_taylor14_p2( r );
      const double em1 = ncfma( r, rq, r );//expm1(r)
      const double T = em1 + ncfma( cc, em1, cc );
      //eps(x):
      double p = ncerf_p9;
      p = ncfma( x, p, ncerf_p8 );
      p = ncfma( x, p, ncerf_p7 );
      p = ncfma( x, p, ncerf_p6 );
      p = ncfma( x, p, ncerf_p5 );
      p = ncfma( x, p, ncerf_p4 );
      p = ncfma( x, p, ncerf_p3 );
      p = ncfma( x, p, ncerf_p2 );
      p = ncfma( x, p, ncerf_p1 );
      p = ncfma( x, p, ncerf_p0 );
      double q = ncerf_q10;
      q = ncfma( x, q, ncerf_q9 );
      q = ncfma( x, q, ncerf_q8 );
      q = ncfma( x, q, ncerf_q7 );
      q = ncfma( x, q, ncerf_q6 );
      q = ncfma( x, q, ncerf_q5 );
      q = ncfma( x, q, ncerf_q4 );
      q = ncfma( x, q, ncerf_q3 );
      q = ncfma( x, q, ncerf_q2 );
      q = ncfma( x, q, ncerf_q1 );
      q = ncfma( x, q, 1.0 );
      const double eps = p / q;
      const double W = ncfma( eps, T, eps + T );//(1+eps)(1+T)-1
      //Anchor c3/(x+c3) = y0*(1+d), via exact 2Sum s+slo=x+c3 and the exact
      //division remainder c3-s*y0:
      const double s = x + ncerf_c3;
      const double sb = s - x;
      const double slo = ( x - ( s - sb ) ) + ( ncerf_c3 - sb );
      const double y0 = ncerf_c3 / s;
      const double d = ncfma( -slo, y0, ncfma( -s, y0, ncerf_c3 ) )
                       * ncerf_invc3;
      const double S = W + ncfma( W, d, d );//(1+W)(1+d)-1
      return { ncfma( y0, S, y0 ), k };
    }
  }

  NCRYSTAL_FMADISPATCH_WINFMA_DECLARE(
    double, ncerf,
    ( double x )
  )
  NCRYSTAL_FMADISPATCH_DECLARATOR_C(double,detail_ncerf,ncerf)
  ( double x )
  {
    NCRYSTAL_FMADISPATCH_WINFMA_FORWARD(ncerf,(x));
    if ( ncisnan( x ) )
      return x;
    const double ax = ncabs( x );
    if ( ax < ncerf_xsplit )
      return ncerf_small( x );
    if ( ax >= ncerf_x1 )
      return std::copysign( 1.0, x );
    const ncerf_tail_t tl = ncerf_tail( ax );
    return std::copysign( ncfma( -tl.v, ncerf_pow2( -tl.k ), 1.0 ), x );
  }

  NCRYSTAL_FMADISPATCH_WINFMA_DECLARE(
    double, ncerfc,
    ( double x )
  )
  NCRYSTAL_FMADISPATCH_DECLARATOR_C(double,detail_ncerfc,ncerfc)
  ( double x )
  {
    NCRYSTAL_FMADISPATCH_WINFMA_FORWARD(ncerfc,(x));
    if ( ncisnan( x ) )
      return x;
    const double ax = ncabs( x );
    if ( ax < ncerf_xsplit )
      return 1.0 - ncerf_small( x );//erfc>0.47, so no loss of precision
    if ( x >= ncerfc_x0 )
      return 0.0;
    if ( x <= -ncerf_x1 )
      return 2.0;
    const ncerf_tail_t tl = ncerf_tail( ax );
    if ( x < 0.0 )
      return ncfma( -tl.v, ncerf_pow2( -tl.k ), 2.0 );
    //Scale in two steps, so only the last (into subnormals) can be inexact:
    const int k1 = tl.k / 2;
    return ( tl.v * ncerf_pow2( -k1 ) ) * ncerf_pow2( k1 - tl.k );
  }

  //////////////////////////////////////////////////////////////////////////////
  // ncdawson: Dawson's integral D(x)=exp(-x^2)*int_0^x exp(t^2)dt. Written
  // from scratch for NCrystal: no third-party Dawson/erfi/Faddeeva
  // implementation was used or consulted. All constants in the generated block
  // are derived with mpmath by the NCDev script gen_ncdawson_approx (see there
  // for details; it also simulates the code below in Python). Design, for
  // x=|x| (D is odd):
  //
  //  x<1         : D = x*(1+t*A(t)), t=x^2, with the rounding error of x*x
  //                compensated via dD/dt (from the ODE D'=1-2xD).
  //  1<=x<6      : D = P_i(x-i-1/2) on [i,i+1), constant term as hi+lo.
  //  6<=x<2^40   : D = (1+u*R(u))/(2x), u=1/x^2, 1/(2x) as y0 plus the
  //                exact division remainder.
  //  x>=2^40     : D = 1/(2x).
  //
  // Every multiply-add is an explicit ncfma and no plain product feeds a plain
  // sum, so results are bit-identical on all platforms. No exp is needed.
  // Worst error vs. correctly rounded values: 1ULP (6M points incl. dense
  // windows at all region edges; subnormal results for x>~2.2e307 too).
  //////////////////////////////////////////////////////////////////////////////

  namespace {

    //Generated by the NCDev script gen_ncdawson_approx (do not edit):
    constexpr double ncdawson_xs = 1.0;
    constexpr double ncdawson_xt = 6.0;
    constexpr double ncdawson_xhuge = 1099511627776.0;
    constexpr double ncdawson_a0 = -0.66666666666666641;
    constexpr double ncdawson_a1 = 0.26666666666665079;
    constexpr double ncdawson_a2 = -0.076190476190124437;
    constexpr double ncdawson_a3 = 0.016931216927234528;
    constexpr double ncdawson_a4 = -0.0030784030516583113;
    constexpr double ncdawson_a5 = 0.0004736003582265255;
    constexpr double ncdawson_a6 = -6.3146395462066368e-05;
    constexpr double ncdawson_a7 = 7.428361224113365e-06;
    constexpr double ncdawson_a8 = -7.8108719805446852e-07;
    constexpr double ncdawson_a9 = 7.3618036445895788e-08;
    constexpr double ncdawson_a10 = -5.9473760120647106e-09;
    constexpr double ncdawson_a11 = 3.1988130927623473e-10;
    constexpr double ncdawson_r0 = 0.50000000000001521;
    constexpr double ncdawson_r1 = 0.7499999999583532;
    constexpr double ncdawson_r2 = 1.8750000399543991;
    constexpr double ncdawson_r3 = 6.5624807338109505;
    constexpr double ncdawson_r4 = 29.536704312656745;
    constexpr double ncdawson_r5 = 161.43662112437437;
    constexpr double ncdawson_r6 = 1174.7716082368468;
    constexpr double ncdawson_r7 = -1933.6358332262118;
    constexpr double ncdawson_r8 = 629088.35022772278;
    constexpr double ncdawson_r9 = -21131658.606239878;
    constexpr double ncdawson_r10 = 557003866.63182795;
    constexpr double ncdawson_r11 = -8177174268.7329359;
    constexpr double ncdawson_r12 = 57975194512.491295;
    constexpr int ncdawson_nmid = 5;
    constexpr int ncdawson_degmid = 18;
    //Rows: P_i coefficients (constant term first), then lo part of constant:
    constexpr double ncdawson_mid[ncdawson_nmid][ncdawson_degmid+2] = {
      { 0.42824907108539861, -0.28474721325619584, -0.0011282512011044498,
        0.1909597267052239, -0.14265566942841293, 0.0092095109758347157,
        0.042947134323580889, -0.021037203590111526, -0.0028478322781573953,
        0.0056242120924654675, -0.0011176966418578709, -0.00071776324844929993,
        0.00036571972268175187, 2.6063280403349802e-05,
        -5.7813665635808344e-05, 7.9577465995610647e-06,
        5.6910799939549977e-06, -1.6778868869385478e-06,
        -2.9455551743213954e-07, 1.1185854267337119e-17 },
      { 0.22308372216743549, -0.1154186108371774, 0.065462804925508072,
        -0.03215893431772978, 0.0074672654344021833, 0.0053963082927904124,
        -0.0069860120551882236, 0.0034482062380335986, -0.00040862589110597853,
        -0.00053925360659957066, 0.00035135206055190239,
        -6.1660025915698084e-05, -3.2867615214457607e-05,
        2.2131664805958414e-05, -3.2058442545585256e-06,
        -1.897593420958592e-06, 9.8528364209731463e-07,
        -3.5470533985565173e-08, -8.6403300470975424e-08,
        -1.3136729660263548e-17 },
      { 0.14962159308075648, -0.047351151565295395, 0.016107437397777393,
        -0.0060165862179501197, 0.0024753071825241698, -0.0010587955683623253,
        0.00041015910224743329, -0.0001076460825424008,
        -8.3494534093594919e-06, 3.0415369107093844e-05,
        -1.9620866008122078e-05, 6.9559498880934721e-06,
        -7.8751089314125852e-07, -6.4613608217550138e-07,
        4.3567447331525175e-07, -1.1713792215943615e-07,
        -3.5668278055014077e-09, 1.5357347292115896e-08,
        -4.9281455644374024e-09, 2.7438239847497416e-18 },
      { 0.11408861022682498, -0.026797492041424821, 0.0065001039595867158,
        -0.0016353171844769839, 0.00042941168527980636,
        -0.00011881415971066221, 3.5084011140131289e-05,
        -1.1161111594248313e-05, 3.7852477574917493e-06,
        -1.3050002172143187e-06, 4.1745055247647034e-07,
        -1.0428104098737264e-07, 8.6368029358562876e-09,
        1.0075809111177337e-08, -7.7170860358781168e-09,
        3.2678636674437645e-09, -8.5770551266640045e-10,
        6.8620875086111711e-11, 4.266119833152317e-11, -2.2694398307828857e-18
        },
      { 0.092493232310754764, -0.01742555541830236, 0.0033473224899082184,
        -0.00065647885079513915, 0.00013165559473272287,
        -2.705076809783254e-05, 5.7078765964690862e-06,
        -1.2407293971238248e-06, 2.7903384868255669e-07,
        -6.5324722795765664e-08, 1.6049776398194086e-08,
        -4.1656209971770351e-09, 1.1468224762611791e-09,
        -3.5768457072730237e-10, 1.072857793787938e-10, 3.1371926366325288e-11,
        -1.8587388029012173e-11, -5.2119708729788428e-11,
        2.1639007705534777e-11, -3.8468200873815567e-18 }
    };
    //End of generated block.

    //D(x) for 0<=x<1:
    ncforceinline double ncdawson_small( double x )
    {
      const double th = x*x;
      const double tl = ncfma( x, x, -th );//x^2=th+tl exactly
      double a = ncdawson_a11;
      a = ncfma( th, a, ncdawson_a10 );
      a = ncfma( th, a, ncdawson_a9 );
      a = ncfma( th, a, ncdawson_a8 );
      a = ncfma( th, a, ncdawson_a7 );
      a = ncfma( th, a, ncdawson_a6 );
      a = ncfma( th, a, ncdawson_a5 );
      a = ncfma( th, a, ncdawson_a4 );
      a = ncfma( th, a, ncdawson_a3 );
      a = ncfma( th, a, ncdawson_a2 );
      a = ncfma( th, a, ncdawson_a1 );
      a = ncfma( th, a, ncdawson_a0 );
      const double q = th * a;
      //With D/x=1+q=f(t), the ODE gives f'(t)=-1-q-A/2:
      const double fp = ncfma( -0.5, a, -1.0 - q );
      return ncfma( x, ncfma( tl, fp, q ), x );
    }

    //D(x) for 1<=x<6:
    ncforceinline double ncdawson_mid_eval( double x )
    {
      const int i = static_cast<int>( x );
      const double* c = ncdawson_mid[ i - 1 ];
      const double h = x - ( static_cast<double>( i ) + 0.5 );//exact
      double p = c[ncdawson_degmid];
      for ( int k = ncdawson_degmid - 1; k >= 1; --k )
        p = ncfma( h, p, c[k] );
      return c[0] + ncfma( h, p, c[ncdawson_degmid+1] );
    }

    //D(x) for 6<=x<2^40:
    ncforceinline double ncdawson_tail( double x )
    {
      const double y0 = 0.5 / x;
      const double rem = ncfma( -x, y0, 0.5 );//exact, 1/(2x)=y0+rem/x
      const double u = 1.0 / ( x * x );
      double r = ncdawson_r12;
      r = ncfma( u, r, ncdawson_r11 );
      r = ncfma( u, r, ncdawson_r10 );
      r = ncfma( u, r, ncdawson_r9 );
      r = ncfma( u, r, ncdawson_r8 );
      r = ncfma( u, r, ncdawson_r7 );
      r = ncfma( u, r, ncdawson_r6 );
      r = ncfma( u, r, ncdawson_r5 );
      r = ncfma( u, r, ncdawson_r4 );
      r = ncfma( u, r, ncdawson_r3 );
      r = ncfma( u, r, ncdawson_r2 );
      r = ncfma( u, r, ncdawson_r1 );
      r = ncfma( u, r, ncdawson_r0 );
      //(y0+rem/x)*(1+u*R) ~= y0*(1+u*R+2*rem):
      return ncfma( y0, ncfma( u, r, 2.0 * rem ), y0 );
    }
  }

  NCRYSTAL_FMADISPATCH_WINFMA_DECLARE(
    double, ncdawson,
    ( double x )
  )
  NCRYSTAL_FMADISPATCH_DECLARATOR_C(double,detail_ncdawson,ncdawson)
  ( double x )
  {
    NCRYSTAL_FMADISPATCH_WINFMA_FORWARD(ncdawson,(x));
    if ( ncisnan( x ) )
      return x;
    const double ax = ncabs( x );
    double res;
    if ( ax < ncdawson_xs )
      res = ncdawson_small( ax );
    else if ( ax < ncdawson_xt )
      res = ncdawson_mid_eval( ax );
    else if ( ax < ncdawson_xhuge )
      res = ncdawson_tail( ax );
    else
      res = 0.5 / ax;//also 0 for inf
    return std::copysign( res, x );
  }

  //////////////////////////////////////////////////////////////////////
  // The Taylor kernels behind sincos_mpi2pi2, cos_mpipi, cos_mpi2pi2 //
  // and sin_mpi2pi2, written as explicit ncfma Horner chains.     //
  //////////////////////////////////////////////////////////////////////

  namespace {


    ncforceinline
    double trig_cos22_from_mx2( double mx2 )
    {
      //cos(x) = 1 + mx2*Horner (Taylor to 22nd order, mx2=-x^2),
      //coefficients 1/(2n)!:
      double q =           8.89679139245057328674889744250246834331248809e-22;
      q = ncfma( mx2, q, 4.1103176233121648584779906184361403746103695e-19 );
      q = ncfma( mx2, q, 1.56192069685862264622163643500573334235194041e-16 );
      q = ncfma( mx2, q, 4.77947733238738529743820749111754402759693765e-14 );
      q = ncfma( mx2, q, 1.14707455977297247138516979786821056662326504e-11 );
      q = ncfma( mx2, q, 2.08767569878680989792100903212014323125434237e-9 );
      q = ncfma( mx2, q, 2.75573192239858906525573192239858906525573192e-7 );
      q = ncfma( mx2, q, 2.48015873015873015873015873015873015873015873e-5 );
      q = ncfma( mx2, q, 1.38888888888888888888888888888888888888888889e-3 );
      q = ncfma( mx2, q, 4.16666666666666666666666666666666666666666667e-2 );
      q = ncfma( mx2, q, 0.5 );
      return ncfma( mx2, q, 1.0 );
    }

    ncforceinline
    double trig_sin19_over_x_from_mx2( double mx2 )
    {
      //sin(x)/x = 1 + mx2*Horner (Taylor to 19th order, mx2=-x^2),
      //coefficients 1/(2n+1)!:
      double p =           8.22063524662432971695598123687228074922073899e-18;
      p = ncfma( mx2, p, 2.81145725434552076319894558301032001623349274e-15 );
      p = ncfma( mx2, p, 7.64716373181981647590113198578807044415510024e-13 );
      p = ncfma( mx2, p, 1.60590438368216145993923771701549479327257105e-10 );
      p = ncfma( mx2, p, 2.50521083854417187750521083854417187750521084e-8 );
      p = ncfma( mx2, p, 2.75573192239858906525573192239858906525573192e-6 );
      p = ncfma( mx2, p, 1.98412698412698412698412698412698412698412698e-4 );
      p = ncfma( mx2, p, 8.33333333333333333333333333333333333333333333e-3 );
      p = ncfma( mx2, p, 1.66666666666666666666666666666666666666666667e-1 );
      return ncfma( mx2, p, 1.0 );
    }
  }

  NCRYSTAL_FMADISPATCH_WINFMA_DECLARE(
    void, sincos_mpi2pi2, ( double A, double* cosA, double* sinA )
  )
  NCRYSTAL_FMADISPATCH_WINFMA_DECLARE( double, cos_mpipi, ( double A ) )
  NCRYSTAL_FMADISPATCH_WINFMA_DECLARE( double, cos_mpi2pi2, ( double x ) )
  NCRYSTAL_FMADISPATCH_WINFMA_DECLARE( double, sin_mpi2pi2, ( double x ) )

  NCRYSTAL_FMADISPATCH_DECLARATOR_C(void,detail_sincos_mpi2pi2,sincos_mpi2pi2)
  ( double A, double* cosA, double* sinA )
  {
    NCRYSTAL_FMADISPATCH_WINFMA_FORWARD(sincos_mpi2pi2,(A,cosA,sinA));
    //NB: no nc_assert here or in the other extern "C" functions below
    //(it can throw, and MSVC assumes extern "C" functions do not:
    //C4297) -- input range asserts live in the NCMath.cc wrappers.
    //Evaluate at A/2 via (shorter, 15th/16th order) Taylor expansions
    //and get final results via double-angle formulas:
    const double x = 0.5 * A;
    const double mx2 = -( x * x );
    double p =           7.64716373181981647590113198578807044415510024e-13;
    p = ncfma( mx2, p, 1.60590438368216145993923771701549479327257105e-10 );
    p = ncfma( mx2, p, 2.50521083854417187750521083854417187750521084e-8 );
    p = ncfma( mx2, p, 2.75573192239858906525573192239858906525573192e-6 );
    p = ncfma( mx2, p, 1.98412698412698412698412698412698412698412698e-4 );
    p = ncfma( mx2, p, 8.33333333333333333333333333333333333333333333e-3 );
    p = ncfma( mx2, p, 1.66666666666666666666666666666666666666666667e-1 );
    const double s2 = x * ncfma( mx2, p, 1.0 );
    double q =           4.77947733238738529743820749111754402759693765e-14;
    q = ncfma( mx2, q, 1.14707455977297247138516979786821056662326504e-11 );
    q = ncfma( mx2, q, 2.08767569878680989792100903212014323125434237e-9 );
    q = ncfma( mx2, q, 2.75573192239858906525573192239858906525573192e-7 );
    q = ncfma( mx2, q, 2.48015873015873015873015873015873015873015873e-5 );
    q = ncfma( mx2, q, 1.38888888888888888888888888888888888888888889e-3 );
    q = ncfma( mx2, q, 4.16666666666666666666666666666666666666666667e-2 );
    q = ncfma( mx2, q, 0.5 );
    const double c2m1 = mx2 * q;//cos(A/2)-1
    const double k = 2.0 * c2m1;
    //sin(A)=2*sin(A/2)*cos(A/2)=(k+2)*s2; cos(A)=1+k*(c2m1+2)/...:
    *sinA = ( k + 2.0 ) * s2;
    *cosA = ncfma( k, ncfma( mx2, q, 2.0 ), 1.0 );
  }

  NCRYSTAL_FMADISPATCH_DECLARATOR_C(double,detail_cos_mpi2pi2,cos_mpi2pi2)
  ( double x )
  {
    NCRYSTAL_FMADISPATCH_WINFMA_FORWARD(cos_mpi2pi2,(x));
    return trig_cos22_from_mx2( -( x * x ) );
  }

  NCRYSTAL_FMADISPATCH_DECLARATOR_C(double,detail_cos_mpipi,cos_mpipi)
  ( double A )
  {
    NCRYSTAL_FMADISPATCH_WINFMA_FORWARD(cos_mpipi,(A));
    //abs/min/copysign tricks reduce the evaluation to [-pi/2,pi/2]:
    const double Aabs = ncabs( A );
    const double x = ncmin( Aabs, kPi - Aabs );
    const double c = trig_cos22_from_mx2( -( x * x ) );
    return std::copysign( c, kPiHalf - Aabs );
  }

  NCRYSTAL_FMADISPATCH_DECLARATOR_C(double,detail_sin_mpi2pi2,sin_mpi2pi2)
  ( double x )
  {
    NCRYSTAL_FMADISPATCH_WINFMA_FORWARD(sin_mpi2pi2,(x));
    return x * trig_sin19_over_x_from_mx2( -( x * x ) );
  }

}

#endif
