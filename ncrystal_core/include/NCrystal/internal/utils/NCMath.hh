#ifndef NCrystal_Math_hh
#define NCrystal_Math_hh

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

#include "NCrystal/core/NCTypes.hh"
#include "NCrystal/internal/utils/NCSpan.hh"
#include "NCrystal/internal/utils/NCFMA.hh"
#include "NCrystal/internal/utils/NCRomberg.hh"
#include <functional>

namespace NCRYSTAL_NAMESPACE {

  //NB: For physics constants, also see NCDefs.hh.

  //Primary constants [NB: Some replicated in Python interface!]:
  constexpr double constant_c  = 299792458e10;// speed of light in Aa/s
  constexpr double constant_dalton2eVc2 =  931494103.72; // amu to eV/c^2 (source: NIST/CODATA 2022)
  constexpr double constant_avogadro = 6.02214076e23; // mol^-1 (exact, SI definition)
  constexpr double constant_dalton2gpermol = constant_dalton2kg*constant_avogadro*1000.0; // dalton to gram/mol
  //NB: constant_dalton2gmol is almost but not quite unity (cf. https://doi.org/10.1007/s00769-013-1004-9)

  constexpr double const_neutron_atomic_mass = const_neutron_mass_amu; // [amu]//obsolete name
  constexpr double constant_planck = 4.135667696923859e-15 ;//[eV*s] (exact: h[J*s]/e[C])
  constexpr double constant_gas_R = 8.31446261815324;// [J/(K*mol) = m^3*Pa/(K*mol) = kg*m^2/(K*mol*s^2)]. Value is exact definition.

  //Derived values:
  constexpr double const_neutron_mass_evc2 = const_neutron_mass_amu * constant_dalton2eVc2 / (constant_c*constant_c);// [ eV/(Aa/s)^2 ]
  constexpr NeutronEnergy const_ekin_2200m_s = NeutronEnergy{0.5 * const_neutron_mass_evc2 * 2200.0e10 * 2200.0e10}; //neutron kinetic energy at 2200m/s [eV]
  constexpr double constant_hbar = constant_planck*kInv2Pi; //[eV*s]
  constexpr double const_hhm = constant_hbar*constant_hbar/const_neutron_mass_evc2;// hbar^2/neutron_mass [ eV*Aa^2 ]
  constexpr double constant_ekin2v = constexpr_sqrt(2.0/const_neutron_mass_evc2);//multiply this with sqrt(ekin[eV]) to get velocity in Aa/s

  //Our own min/max/abs to make sure only double versions are used:
  ncforceinline double ncmin(double, double);
  ncforceinline double ncmax(double, double);
  ncforceinline double ncclamp(double val, double low, double up);//returns val, clamped to interval [low,up]
  double ncclamp(double val, PairDD low_and_up);
  ncforceinline double ncabs(double);
  ncforceinline bool ncisnan(double);
  ncforceinline bool ncisinf(double);
  ncforceinline bool ncisnanorinf(double);

  //Exactly x-std::round(x) for finite x (the signed distance to the nearest
  //integer, ties as std::round, +0 for integers), without the slow library
  //call:
  ncforceinline double ncminusround(double);

  //Versions with multiple parameters:
  ncforceinline double ncmin(double, double, double);
  ncforceinline double ncmax(double, double, double);
  ncforceinline double ncmin(double, double, double, double);
  ncforceinline double ncmax(double, double, double, double);

  //Various constexpr versions (not efficient for runtime usage):
  //NB: See NCDefs.hh for max/gdc/lcm functions:
  template<class TInt>
  constexpr TInt ncconstexpr_ispow2( TInt );
  template<class TInt>
  constexpr TInt ncconstexpr_roundupnextpow2( TInt );
  constexpr unsigned ncconstexpr_log10ceil(unsigned);

  //Check that span contains values that could be a grid. I.e. has at least two
  //entries and consists of sorted unique finite values.
  bool nc_is_grid(Span<const double>);

  //sinus/cosine options (indicated approximate timings from 2014 thinkpad with gcc 6.3.1):
  void sincos(double A,double&cosA, double& sinA);//slow cos(A) and sin(A) for any A   [40ns/call]  NB: See also sincos_fast below!!!!
  void sincos_mpi256pi256(double A, double& cosA, double& sinA);//Requires -pi/256<=A<=pi/256 [ 3ns/call]
  void sincos_mpi8pi8(double A, double& cosA, double& sinA);//Requires -pi/8<=A<=pi/8  [ 6ns/call]
  void sincos_mpi2pi2(double A, double& cosA, double& sinA);//Requires -pi/2<=A<=pi/2  [ 9ns/call]
  void sincos_mpipi(double A, double& cosA, double& sinA);//Requires -pi<=A<=pi        [14ns/call]
  void sincos_0pi32(double A, double& cosA, double& sinA);//Requires 0<=A<=3pi/2.      [13ns/call]
  void sincos_02pi(double A, double& cosA, double& sinA);//Requires 0<=A<=2pi          [14.5ns/call]
  void sincos_0pi(double A, double& cosA, double& sinA);//same as sincos_0pi32, but asserts that 0<=A<=pi
  void sincos_mpi8pi8_lowres(double A, double& cosA, double& sinA);//As sincos_mpi8pi8 but absolute precision is at worst 5e-8 [3ns/call].
  double cos_02pi(double A);//Requires 0<=A<=2pi          [11ns/call]
  double cos_mpipi(double A);//Requires -pi<=A<=pi        [9.7ns/call]
  double cos_mpi2pi2(double A);//Requires -pi/2<=A<=pi/2  [7.6ns/call]
  double cos_mpi8pi8(double A);//Requires -pi/8<=A<=pi/8  [4.7ns/call]
  double sin_02pi(double A);//Requires 0<=A<=2pi          [8.8ns/call]
  double sin_mpipi(double A);//Requires -pi<=A<=pi        [8.3ns/call]
  double sin_mpi2pi2(double A);//Requires -pi/2<=A<=pi/2  [6.4ns/call]
  double sin_mpi8pi8(double A);//Requires -pi/8<=A<=pi/8  [4.7ns/call]

  //Functions which remaps arguments and calls sincos_02pi for a potential
  //factor of 3 speedup. To be conservative we do not retrofit this into the
  //sincos(..)  function above (yet).:
  struct sincosval_t { double sin, cos; };
  sincosval_t sincos_2pix( double );//Returns { sin(2*pi*x), cos(2*pi*x) }
  sincosval_t sincos_fast( double );//Returns { sin(x), cos(x) }

  //Approximations for exponential function (errors is 0.7e-10 or better):
  double exp_negarg_approx(double x);//error smaller than 0.7e-10, negative arguments only (slightly faster)
  double exp_approx(double x);//error smaller than 0.7e-10
  double exp_smallarg_approx(double x);//7th order Taylor expansion
  double atan_smallarg_approx(double x);//9th order Taylor expansion. Error smaller than 1e-5 for |x|<0.442, 1e-3 for |x|<0.68, 1e-2 for |x|<0.85.
  double atan_approx(double x);//calling atan_smallarg_approx when |x|<0.442 and falling back to std::atan and exact results otherwise.
  double expm1_smallarg_approx(double x);//7th order Taylor expansion

  //Cross platform reproducible alternatives to libm functions for which the std
  //libm variant might differ slightly across platforms.:
  double stable_exp(double);
  double stable_expm1(double);
  double stable_tanh(double);
  double stable_sinh(double);
  double stable_log(double);
  sincosval_t stable_sincos( double );//Alias for sincos_fast (radians)

  //Sine and cosine of an angle in degrees (cross platform reproducible):
  //values at multiples of 30 and 45 degrees are the correctly rounded exact
  //values (e.g. cos(90)=0, cos(60)=0.5, cos(30)=sqrt(3)/2). Other angles are
  //reduced exactly to [0,45] degrees and evaluated with sincos_mpi2pi2:
  sincosval_t stable_sincos_deg( double );

  //Fully cross platform reproducible error functions (and fast):
  double ncerf( double x );
  double ncerfc( double x );

  //Dawson's integral D(x)=exp(-x^2)*int_0^x exp(t^2)dt, fully cross platform
  //reproducible (within 1ULP of correctly rounded results):
  double ncdawson( double x );

  //Complete elliptic integral of the first kind, K(m), as a function of the
  //complementary parameter mc=1-m (0<=mc<=1), so it stays accurate for m->1.
  //Returns infinity for mc=0. Fully cross platform reproducible.
  double ncellipkc( double mc );

  //Evaluate erfc(a)-erfc(b) in a relatively numerically safe
  //manner and with as few actual erfc evaluations as possible:
  double erfcdiff(double a, double b);

  //Returns exp(b)*erfc(x), which has the advantage that when b ~= x^2, it
  //cancels out the exp(-x^2) behaviour of erfc at high x, thus enabling
  //meaningful (rescaled) evaluations of erfc tails (which would otherwise be
  //loss due to numerical precision issues):
  double erfc_rescaled(double x, double b);

  //Evenly spaced points (like Numpy equivalent functions):
  VectD linspace(double start, double stop, unsigned num);
  VectD logspace(double start, double stop, unsigned num);
  VectD geomspace(double start, double stop, unsigned num);


  //Pts spaced as xi== start + (stop-start)*(i/(num-1))^p. For p>1 this is like
  //linspace, and as p increases pts will cluster more towards the lower end of
  //the interval.
  VectD powspace(double start, double stop, unsigned num, double p );

  //misc:
  constexpr double constexpr_sqrt(double);//compile time sqrt
  inline constexpr double ncsquare( double x ) noexcept { return x*x; }
  inline constexpr double nccube( double x ) noexcept { return x*x*x; }
  bool isPrime(unsigned n);//simple O(n^0.5) implementation
  bool intervalsOverlap(double a0, double b0, double a1, double b1);
  bool intervalsOverlap( const PairDD&, const PairDD& );
  bool intervalsDisjoint(double a0, double b0, double a1, double b1);

  //Convert a count (e.g. a requested number of samples) to std::size_t,
  //throwing BadInput if it does not fit (only possible on 32bit platforms):
  std::size_t countToSizeT( std::uint64_t n );

#ifndef NDEBUG
  //For checking ncrestrict marked arrays in nc_assert(..).
  template <class TValue>
  inline bool buffersDisjoint( const TValue* a, std::size_t an,
                               const TValue* b, std::size_t bn )
  {
    const auto ab = reinterpret_cast<std::uintptr_t>(a);
    const auto ae = ab + an * sizeof(TValue);
    const auto bb = reinterpret_cast<std::uintptr_t>(b);
    const auto be = bb + bn * sizeof(TValue);
    return ae <= bb || be <= ab;
  }
#endif

  //Quick check that a<=x<=b (do not use if a or b might be infinite):
  bool valueInInterval(double a, double b, double x);
  bool valueInInterval( const PairDD& ab, double x);

  //If [a,b] is an interval, then calculates the position c = a + relpos*(b-a)
  //in a numerically stable way. Usually 0<=relpos<=1 but that is not strictly
  //speaking a requirement.
  double intervalPos(double a, double b, double relpos);
  //Same, but with a strict requirement that 0<=relpos<=1 and a strong guarantee
  //that output is in [a,b]:
  double intervalPos01(double a, double b, double relpos);

  //Linear interpolation, from a at t=0 to b at t=1 (a,b need not be ordered and
  //t outside [0,1] simply extrapolates). Is inlined and uses ncfma.
  double nclerp(double a, double b, double t);

  //Evaluates the cubic c0+u*(c1+u*(c2+u*c3)) from its 4 coefficients:
  double evalCubicU( const double* c, double u );

  class Fct1D {
  public:
    //A very basic function object based on dynamic polymorphism (we can replace
    //with c++11 lambdas now c++98 support has been dropped).
    Fct1D(){};
    virtual ~Fct1D();
    virtual double eval(double x) const = 0;
  };

  //estimate f'(x) derivatives numerically, based on Taylor expansions and
  //Richardson's extrapolation formulas, by evaluating the function at points
  //within |h| of x. In the absense of numerical uncertainties, the error one
  //the returned estimates should be O(h^order), but estimates based on higher
  //orders or very low values of h might suffer from numerical uncertainties.
  double estimateDerivative(const Fct1D*, double x, double h = 1e-4, unsigned order=6);//order must be 4 or 6
  double estimateSingleSidedDerivative(const Fct1D*, double x, double h, unsigned order=4);//order must be 1,2,3 or 4, sign of h gives evaluation side.

  //Root finding:
  double findRoot(const Fct1D*f,double a, double b, double acc = 1e-13);

  template <class Func>
  double findRoot2(Func&& f,double a, double b, double acc = 1e-13);

  class CosSinGridGen {
  public:
    //Helper class for looping through a set of equidistant points and getting
    //the cos/sin values with the use of sin/cos addition formulas, rather than
    //trigonometric calls (except for every 128 points, to prevent numerical
    //drifting). Use like this to loop over n points uniformly spaced between
    //offset and offset+(n-1)*delta (thus to loop from phimin to phimax, put
    //offset=phimin and delta = (phimax-phimin)/(n-1):
    //
    //
    //   CosSinGridGen grid(n,offset,delta);
    //   do {
    //     std::cout <<grid.current_cosval()<< " "<<grid.current_sinval()<<std::endl;
    //   } while (grid.step());
    //
    //If the small_angles flag is enabled, offset and delta must be in [0,3pi/2]
    //and [0,pi/8] respectively, which allows faster initialisation.
    CosSinGridGen( unsigned n, double offset, double delta, bool small_angles = true );
    ~CosSinGridGen(){}
    bool step();
    double current_cosval() const { return m_c; }
    double current_sinval() const { return m_s; }
  private:
    static constexpr unsigned recalcfreq = 128;
    double m_c, m_s;
    double m_cd, m_sd;
    unsigned m_left, m_recalc;
    double m_phimax, m_negdelta;
  };

  class StableSumKahan;

  class StableSum {
  public:
    //Numerically stable summation, based on Neumaier's
    //algorithm (doi:10.1002/zamm.19740540106).
    void add(double);
    void add(const StableSum&);
    void add(const StableSumKahan&);
    double sum() const;
    double value() const { return sum(); }
    void mult(double f) { m_sum *= f; m_correction *= f; }
    StableSum() = default;
    StableSum( double v ) : m_sum(v) {}
    StableSum( const StableSum& o )
      : m_sum(o.m_sum), m_correction(o.m_correction) {}
    StableSum clone() const { return StableSum(*this); }
    void addPosVal(double);
  private:
    double m_sum = 0.0, m_correction = 0.0;
  };

  class StableSumKahan {
  public:
    //This one is based on Kahan summation, which can be a lot faster than
    //Neumaiers summation. It is provided only to be used with non-negative
    //summation terms, where Kahan summation has a similar corrective
    //performance to Neumaier summation.
    //fixme: this class needs unit tests
    void add(double);
    //Adds a*b, with the multiplication explicitly fused into the summation
    //(a plain add(a*b) might or might not be fused, depending on platform):
    void addProduct(double a, double b);
    void add(const StableSumKahan& o) { add(o.sum()); }
    double sum() const;
    double sumUncorrected() const { return m_sum; }//not for normal usage
    double value() const { return sum(); }
    void mult(double f) { nc_assert(f>=0.0); m_sum *= f; m_correction *= f; }
    StableSumKahan() = default;
    StableSumKahan( double v ) : m_sum(v) { nc_assert( v>=0.0 ); }
    StableSumKahan( const StableSumKahan& o )
      : m_sum(o.m_sum), m_correction(o.m_correction) {}
    void set( const StableSumKahan& o )
    {
      m_sum = o.m_sum;
      m_correction = o.m_correction;
    }
  private:
    double m_sum = 0.0, m_correction = 0.0;
  };


  template<typename T, typename Container>
  inline bool hasValue(const Container & c, const T & value)
  {
    using std::begin;
    using std::end;
    auto itE = end(c);
    return std::find(begin(c), itE, value) != itE;
  }

  VectD::const_iterator findClosestValInSortedVector(const VectD& v, double value);

  //Test equality of floating point numbers, within relative and absolute tolerances:
  bool floateq(double a, double b, double rtol=1.0e-6, double atol=1.0e-6);

  //Numerical integration (see NCRomberg.hh for more flexible Romberg integration):
  template <class Func>
  double integrateSimpsons(const Func& f, double a, double b, unsigned n);
  template <class Func>
  double integrateTrapezoidal(const Func& f, double a, double b, unsigned n);
  template <class Func>
  double integrateRomberg17(Func&& f, double a, double b);
  template <class Func>
  double integrateRomberg33(Func&& f, double a, double b);
  template <class Func>
  double integrateRombergFlex(Func&& f, double a, double b,
                              double prec=1e-12, unsigned minlvl = 3, unsigned maxlvl = 10 );


  //Reduce pts on y(x) curve by removing internal points that are least
  //important for overall shape. It uses a strategy considering both the change
  //in area of y-curve, area of ln(y) curve, and that there should not be too
  //large gaps.
  //
  //The tail_floor parameter should reflect the smallest meaningful or
  //numerically reliable function value relative to its maximum. The
  //equidistant_fraction parameter sets aside a fraction of the final points in
  //order to prevent too large gaps along x between points - even where the
  //y-values might be constant. This prevents gaps when there are a few peaks
  //over a constant background.
  struct PtReduceCfg {
    double equidistant_fraction = 0.15;
    double tail_floor = 1e-50;
  };
  std::pair<VectD,VectD> reducePtsInDistribution( Span<const double> x,
                                                  Span<const double> y,
                                                  std::size_t targetN,
                                                  const PtReduceCfg& cfg = {} );

  //Alternative to reducePtsInDistribution which is intended to be more stable
  //in the presence of noise. Thus, rather than iteratively removing the least
  //important point (which causes unstable cascading changes in point
  //selections, if there are many unimportant points only distinguished by
  //noise), it creates the cumulative distribution of point importance, and
  //places points at equal steps therein.
  std::pair<VectD,VectD> reducePtsByEquidistribution( Span<const double> x,
                                                      Span<const double> y,
                                                      std::size_t targetN,
                                                      const PtReduceCfg& cfg = {} );

  //Another alternative, as reducePtsByEquidistribution, except that the
  //curvature estimate uses more points on either side (halfWidth points on
  //either side; halfWidth=1 use a 3-point estimate), making the point selection
  //less sensitive to numerical noise in the y-values (e.g. from FFT-based
  //convolutions).
  std::pair<VectD,VectD>
  reducePtsByEquidistributionRobust( Span<const double> x,
                                     Span<const double> y,
                                     std::size_t targetN,
                                     std::size_t halfWidth = 3,
                                     const PtReduceCfg& cfg = {} );

  //Vector utilities:
  inline void vectorAppend(VectD& v1, const VectD& v2);//appends contents of v2 to v1
  template<class TVector, class Func>
  inline TVector vectorTrf(const TVector&, const Func&);//create new vector of same type with function applied to all elements
  //Access vector contents with .at() in debug builds and [] in optimised builds
  template <class TVector>
  typename TVector::value_type& vectAt(TVector& v, typename TVector::size_type idx);
  template <class TVector>
  const typename TVector::value_type& vectAt(const TVector& v, typename TVector::size_type idx);

  //Hashing utils (std::size_t is chosen for compatibility with std::hash):
  typedef std::size_t HashValue;
  template <class T>
  HashValue calcHash(const T&);
  template <class T>
  void hash_combine(HashValue& seed, const T&);
  template <class TContainer>
  HashValue hashContainer(const TContainer& v);

}


////////////////////////////
// Inline implementations //
////////////////////////////

//Notice that the usage of e.g. std::min rather than std::fmin, and the order
//switching of parameters passed to those functions is rather important, as it
//has to be just like this in order to end with minimal set of instructions (in
//any clang or gcc-trunk April-2020: just 1 per std::min/std::max call, no more):
//NB: the expressions below are exactly those of std::min(b,a)/std::max(b,a),
//written out so debug builds do not pay for an extra call:
ncforceinline double NCrystal::ncmin(double a, double b) { return a < b ? a : b; }
ncforceinline double NCrystal::ncmax(double a, double b) { return b < a ? a : b; }
ncforceinline double NCrystal::ncmax(double a, double b, double c) { return ncmax(ncmax(a,b),c); }
ncforceinline double NCrystal::ncmin(double a, double b, double c) { return ncmin(ncmin(a,b),c); }
ncforceinline double NCrystal::ncmin(double a, double b, double c, double d) { return ncmin(ncmin(a,b),ncmin(c,d)); }
ncforceinline double NCrystal::ncmax(double a, double b, double c, double d) { return ncmax(ncmax(a,b),ncmax(c,d)); }
inline double NCrystal::ncclamp(double val, PairDD low_and_up) { return ncclamp(val,low_and_up.first,low_and_up.second); }

inline constexpr unsigned NCrystal::ncconstexpr_log10ceil( unsigned val )
{
  return val < 10u ? 1u : 1u + ncconstexpr_log10ceil( val / 10u );
}

namespace NCRYSTAL_NAMESPACE {
  namespace detail {
    template<class TInt>
    inline static constexpr TInt ncconstexpr_ispow2_helper( TInt a, TInt k )
    {
      return a <= k ? (a==k) : ncconstexpr_ispow2_helper(a,k*2);
    }
  }
}
template<class TInt>
inline constexpr TInt NCrystal::ncconstexpr_ispow2( TInt a )
{
  return detail::ncconstexpr_ispow2_helper<TInt>(a, 1);
}

template<class TInt>
constexpr TInt NCrystal::ncconstexpr_roundupnextpow2( TInt a )
{
  return ncconstexpr_ispow2(a) ? a : ncconstexpr_roundupnextpow2( a + 1 );
}

//Builtins where available, so debug builds do not pay for extra calls:
ncforceinline double NCrystal::ncabs(double a)
{
#if defined(__GNUC__) || defined(__clang__)
  return __builtin_fabs(a);
#else
  static_assert(std::is_same<decltype(std::abs(0.0)), double>::value,
                "header issues detected: std::abs not returning a double");
  return std::abs(a);
#endif
}
ncforceinline bool NCrystal::ncisnan(double a)
{
#if defined(__GNUC__) || defined(__clang__)
  return __builtin_isnan(a);
#else
  return std::isnan(a);
#endif
}
ncforceinline bool NCrystal::ncisinf(double a)
{
#if defined(__GNUC__) || defined(__clang__)
  return __builtin_isinf(a);
#else
  return std::isinf(a);
#endif
}
ncforceinline bool NCrystal::ncisnanorinf(double a) { return ncisnan(a) || ncisinf(a); }

ncforceinline double NCrystal::ncminusround(double x)
{
  nc_assert( std::isfinite( x ) );
  if ( !( ncabs( x ) < 4503599627370496.0 ) )
    return 0.0;//doubles of magnitude 2^52 or more are all integers
  //Exact remainder of truncation (as x and the integer part are close):
  const double f = x - static_cast<double>( static_cast<std::int64_t>( x ) );
  //(+0.0, since x-std::round(x) is never -0):
  return ( f >= 0.5 ? f - 1.0 : ( f <= -0.5 ? f + 1.0 : f ) ) + 0.0;
}

ncforceinline double NCrystal::ncclamp(double val, double low, double up)
{
  nc_assert(up>=low);
  //NB: C++17 has std::clamp, not sure if it is more efficient. The version here
  //was checked to produce just two instructions (do NOT change argument order
  //here, or it will generate more instructions).
  return ncmin(ncmax(val,low),up);
}

inline bool NCrystal::intervalsOverlap( const PairDD& x, const PairDD& y )
{
  return intervalsOverlap( x.first, x.second, y.first, y.second );
}

inline NCrystal::sincosval_t NCrystal::sincos_2pix( double x )
{
  //NB: We used to simply return PairDD but that triggers annoying gcc warning
  //on arm, like discussed on https://stackoverflow.com/questions/77729813
  //Moving to a custom struct solves the issue.
  sincosval_t res;
#if 0
  //old version:
  sincos_02pi((x-std::floor(x))*k2Pi,res.cos,res.sin);
#else
  //version which pulls out the sincos_02pi internals to fma-proof the
  //subtraction by kPi:
  const double u = x - std::floor(x);//in [0,1)
  const double Am = ncfma( u, k2Pi, -kPi );//u*2pi-pi, in [-pi,pi]
  const double Amabs = ncabs( Am );
  sincos_mpi2pi2( ncmin( Amabs, kPi - Amabs ), res.cos, res.sin );
  res.cos = std::copysign( res.cos, Amabs - kPiHalf );
  res.sin = std::copysign( res.sin, -Am );
#endif
  return res;
}

inline NCrystal::sincosval_t NCrystal::sincos_fast( double x )
{
  return sincos_2pix( x * kInv2Pi );
}

inline NCrystal::sincosval_t NCrystal::stable_sincos( double x )
{
  return sincos_fast( x );
}

inline void NCrystal::sincos(double A,double&cosA, double& sinA)
{
  cosA = std::cos(A);
  sinA = std::sin(A);
}

inline void NCrystal::sincos_mpi8pi8_lowres(double A, double& cosA, double& sinA) {
  nc_assert(ncabs(A)<=kPi*0.12500001);
  double mx2 = -A*A;
  sinA = A*(1.0 + mx2 * ( 1.66666666666666666666666666666666666666666667e-1 // - x^3 / 3!
                + mx2 * ( 8.33333333333333333333333333333333333333333333e-3 // + x^5 / 5!
                + mx2 * ( 1.98412698412698412698412698412698412698412698e-4 // - x^7 / 7!
                           ))));
  cosA = 1.0 + mx2 * ( 0.5 // - x^2 / 2!
             + mx2 * ( 4.16666666666666666666666666666666666666666667e-2 // + x^4 / 4!
             + mx2 * ( 1.38888888888888888888888888888888888888888889e-3 // - x^6 / 6!
                       )));
}

inline void NCrystal::sincos_mpi256pi256(double A, double& cosA, double& sinA)
{
  nc_assert(ncabs(A)<=kPi*0.003906250001);
  sincos_mpi8pi8_lowres(A,cosA,sinA);
}

inline void NCrystal::sincos_mpipi(double A, double& cosA, double& sinA) {
  nc_assert(A>=-kPi&&A<=kPi);
  //Use abs/min/copysign tricks to actually do the evaluation in [-pi/2,pi/2].
  double Aabs = ncabs(A);
  nc_assert(Aabs<=kPi);
  sincos_mpi2pi2(ncmin(Aabs,kPi-Aabs),cosA,sinA);
  cosA = std::copysign(cosA,kPiHalf-Aabs);
  sinA = std::copysign(sinA,A);
}

inline void NCrystal::sincos_0pi32(double A, double& cosA, double& sinA) {
  //Like sincos_mpipi, but without need to deal with negative A's. Works until 3pi/2.
  nc_assert(A>=0.0&&A<=1.5*kPi);
  sincos_mpi2pi2(ncmin(A,kPi-A),cosA,sinA);
  cosA = std::copysign(cosA,kPiHalf-A);
}

inline void NCrystal::sincos_0pi(double A, double& cosA, double& sinA) {
  //Like sincos_mpipi, but without need to deal with negative A's. Works until 3pi/2.
  nc_assert(A>=0.0&&A<=kPi);
  sincos_mpi2pi2(ncmin(A,kPi-A),cosA,sinA);
  cosA = std::copysign(cosA,kPiHalf-A);
}

inline void NCrystal::sincos_02pi(double A, double& cosA, double& sinA) {
  nc_assert(A>=0.0&&A<=k2Pi);
  //Inlining sincos_mpipi code for A->A-kPi, with a final sign flip for both
  //output values.
  A -= kPi;
  double Aabs = ncabs(A);
  nc_assert(Aabs<=kPi);
  sincos_mpi2pi2(ncmin(Aabs,kPi-Aabs),cosA,sinA);
  cosA = std::copysign(cosA,Aabs-kPiHalf);
  sinA = std::copysign(sinA,-A);
}

inline double NCrystal::cos_02pi(double A) {
  nc_assert(A>=0.0&&A<=k2Pi);
  A-=kPi;
  return std::copysign(cos_mpipi(A),ncabs(A)-kPiHalf);
}

inline double NCrystal::sin_02pi(double A) {
  nc_assert(A>=0.0&&A<=k2Pi);
  A -= kPi;
  double Aabs = ncabs(A);
  double Sabs = sin_mpi2pi2(ncmin(Aabs,kPi-Aabs));
  return std::copysign(Sabs,-A);
}

inline bool NCrystal::intervalsOverlap(double a0, double b0, double a1, double b1)
{
  nc_assert(a0<=b0&&a1<=b1);
  return a1<=b0 && a0 <= b1;
}

inline bool NCrystal::intervalsDisjoint(double a0, double b0, double a1, double b1)
{
  nc_assert(a0<=b0&&a1<=b1);
  return a1 > b0 || a0 > b1;
}

inline bool NCrystal::valueInInterval(double a, double b, double x)
{
  nc_assert( !ncisnan(a) );
  nc_assert( !ncisnan(b) );
  nc_assert( !ncisnan(x) );
  nc_assert(b>=a);
  return (a<=x) & (x<=b);
}

inline bool NCrystal::valueInInterval( const PairDD& ab, double x)
{
  return valueInInterval(ab.first,ab.second,x);
}

inline double NCrystal::intervalPos(double a, double b, double relpos)
{
  nc_assert( std::isfinite(a) );
  nc_assert( std::isfinite(b) );
  nc_assert( !ncisnan(relpos) );
  nc_assert( b >= a );
  return ncfma(relpos, b, (1.0-relpos)*a);
}

inline double NCrystal::intervalPos01(double a, double b, double relpos)
{
  nc_assert( std::isfinite(a) );
  nc_assert( std::isfinite(b) );
  nc_assert( !ncisnan(relpos) );
  nc_assert( b >= a );
  nc_assert( 0.0 <= relpos );
  nc_assert( relpos <= 1.0 );
  return ncclamp(ncfma(relpos, b, (1.0-relpos)*a),a,b);
}

ncforceinline double NCrystal::evalCubicU( const double* c, double u )
{
  return ncfma( ncfma( ncfma( c[3], u, c[2] ), u, c[1] ), u, c[0] );
}

inline double NCrystal::nclerp(double a, double b, double t)
{
  //fixme: these asserts make hot loops much slower in debug builds. Revisit.
  nc_assert( std::isfinite(a) );
  nc_assert( std::isfinite(b) );
  nc_assert( std::isfinite(t) );
  return ncfma( t, b - a, a );//most accurate of the forms tried, exact at t=0
}

namespace NCRYSTAL_NAMESPACE {
  namespace detail {
    //1+x/2+x^2/6+...+x^6/5040 (Horner's method with ncfma throughout for
    //reproducibility):
    inline double expm1_smallarg_poly( double x )
    {
      double p = 0.00019841269841269841269841269841269841;
      p = ncfma( x, p, 0.00138888888888888888888888888888888889 );
      p = ncfma( x, p, 0.00833333333333333333333333333333333333 );
      p = ncfma( x, p, 0.04166666666666666666666666666666666667 );
      p = ncfma( x, p, 0.16666666666666666666666666666666666667 );
      p = ncfma( x, p, 0.5 );
      return ncfma( x, p, 1.0 );
    }
  }
}

inline double NCrystal::exp_smallarg_approx( double x )
{
  //7th order taylor expansion
  return ncfma( x, detail::expm1_smallarg_poly( x ), 1.0 );
}

inline double NCrystal::expm1_smallarg_approx( double x )
{
  //7th order taylor expansion
  return x * detail::expm1_smallarg_poly( x );
}

inline double NCrystal::exp_negarg_approx( double x )
{
  nc_assert(x<=0.0);
  if (x<-0.1) {
    //Bring into range where approximation below is good, by using:
      // exp(x) = exp(x/n)^n with n=2^8
    double y = exp_negarg_approx(x*0.00390625);
    y*=y; y*=y; y*=y; y*=y;
    y*=y; y*=y; y*=y; y*=y;
    return y;
  }
  //7th order taylor expansion:
  return exp_smallarg_approx(x);
}

inline double NCrystal::exp_approx(double x)
{
  return x>0.0 ? 1.0/exp_negarg_approx(-x) : exp_negarg_approx(x);
}

inline double NCrystal::atan_smallarg_approx(double x) {
  //Taylor expansion: x-x^3/3+x^5/5-x^7/7+x^9/9 (next omitted term is -x^11/11):
  double x2 = x*x;
  return x*(1.0+x2*(-0.333333333333333333333333333333333333+x2*(0.2
       +x2*(-0.142857142857142857142857142857142857+0.111111111111111111111111111111111111*x2))));
}

inline double NCrystal::atan_approx(double x)
{
  //arctan, valid to 5 significant digits everywhere
  double x2 = x*x;
  if (x2<0.195364) {
    //Taylor expansion: x-x^3/3+x^5/5-x^7/7+x^9/9 (next omitted term is -x^11/11):
    return x*(1.0+x2*(-0.333333333333333333333333333333333333+x2*(0.2
       +x2*(-0.142857142857142857142857142857142857+0.111111111111111111111111111111111111*x2))));
  }
  return std::atan(x);
}

inline NCrystal::CosSinGridGen::CosSinGridGen( unsigned n, double offset, double delta, bool small_angles )
  : m_left(n-1),
    m_recalc(((recalcfreq-1)+(n/recalcfreq)*recalcfreq)-n),
    m_phimax(offset+(n-1)*delta),
    m_negdelta(-delta)
{
  nc_assert(n>0);
  if (small_angles) {
    sincos_0pi32(offset,m_c,m_s);
    sincos_mpi8pi8(delta,m_cd,m_sd);
  } else {
    sincos(offset,m_c,m_s);
    sincos(delta,m_cd,m_sd);
  }
}

inline bool NCrystal::CosSinGridGen::step() {
  if (!m_left)
    return false;
  --m_left;
  if ((m_left+m_recalc)%recalcfreq) {
    //Advance using addition formulas (aka rotations) instead of expensive
    //trigonometric calls:
    //       cos(val+delta) = cos(val)*cos(delta)-sin(val)*sin(delta)
    //       sin(val+delta) = cos(val)*sin(delta)+sin(val)*cos(delta)
    double c = m_c*m_cd-m_s*m_sd;
    m_s = m_c*m_sd+m_s*m_cd;
    m_c = c;
  } else {
    //For numerical stability we combat drifting values by occasionally
    //recalculating precise values:
    double v = m_phimax+m_negdelta*m_left;
    sincos(v,m_c,m_s);
  }
  return true;
}

inline void NCrystal::StableSumKahan::add( double x )
{
  nc_assert( x>=0.0 );
  const double y = x - m_correction;
  const double t = m_sum + y;
  m_correction = (t - m_sum) - y;
  m_sum = t;
}

inline void NCrystal::StableSumKahan::addProduct( double a, double b )
{
  nc_assert( a*b>=0.0 );
  const double y = ncfma( a, b, -m_correction );
  const double t = m_sum + y;
  m_correction = (t - m_sum) - y;
  m_sum = t;
}

inline void NCrystal::StableSum::add( double x )
{
  const double t = m_sum + x;
  m_correction += ncabs(m_sum)>=ncabs(x) ? (m_sum-t)+x : (x-t)+m_sum;
  m_sum = t;
}

inline void NCrystal::StableSum::addPosVal( double x )
{
  nc_assert(x>=0.0);
  const double t = m_sum + x;
  m_correction += ncabs(m_sum)>=x ? (m_sum-t)+x : (x-t)+m_sum;
  m_sum = t;
}

inline void NCrystal::StableSum::add( const StableSum& o )
{
  //fixme: unit test various scenarios with this and other new stablesum
  //functions, involving all kinds of catastrophic cancellation.!
  double t = m_sum + o.m_sum;
  double c( ncabs(m_sum) >= ncabs(o.m_sum)
            ? ((m_sum - t) + o.m_sum)
            : ((o.m_sum - t) + m_sum) );
  m_correction = c + m_correction + o.m_correction;
  m_sum = t;
}

inline void NCrystal::StableSum::add( const StableSumKahan& o )
{
  add( o.sum() );
}

inline double NCrystal::StableSum::sum() const
{
  return m_sum + m_correction;
}

inline double NCrystal::StableSumKahan::sum() const
{
  return m_sum - m_correction;//correction sign convention differs from Neumaier
}

inline bool NCrystal::floateq(double a, double b, double rtol, double atol)
{
  nc_assert(!std::isnan(a));
  nc_assert(!std::isnan(b));
  if ( std::isinf(a) || std::isinf(b) ) {
    return a == b;
  } else {
    return ncabs(a-b) <= ncfma( 0.5 * rtol, ncabs(a) + ncabs(b), atol );
  }
}

template <class Func>
inline double NCrystal::integrateSimpsons(const Func& f, double a, double b, unsigned n) {
  nc_assert(b>a&&n>1);
  if (n%2==0)
    n+=1;//ensure odd
  StableSum res;
  const double dx = (b-a)/(n-1);
  res.add(f(a)*0.5);
  const unsigned nm1(n-1);
  for (unsigned i = 1; i < nm1; i+=2)
    res.add(f(a + i * dx)*2.0);
  for (unsigned i = 2; i < nm1; i+=2)
    res.add(f(a + i * dx));
  res.add(f(b)*0.5);
  return res.sum()*dx*(2.0/3.0);
}

template <class Func>
inline double NCrystal::integrateTrapezoidal(const Func& f, double a, double b, unsigned n) {
  nc_assert(b>a&&n>1);
  StableSum res;
  const double dx = (b-a)/(n-1);
  res.add(f(a)*0.5);
  const unsigned nm1(n-1);
  for (unsigned i = 1; i < nm1; ++i)
    res.add(f(a + i * dx));
  res.add(f(b)*0.5);
  return res.sum()*dx;
}

template <class Func>
inline double NCrystal::integrateRomberg17(Func&& f, double a, double b)
{
  auto callf = [&f]( double x ) -> double { return f(x); };
  struct R17 final : public Romberg {
    decltype(callf) m_f;
    R17(decltype(callf)&& ff) : m_f(std::move(ff)) {}
    double evalFunc(double x) const override { return m_f(x); }
    bool accept(unsigned, double, double,double,double) const override { return true; }
  };
  return R17(std::move(callf)).integrate(a,b);
}

template <class Func>
inline double NCrystal::integrateRomberg33(Func&& f, double a, double b)
{
  auto callf = [&f]( double x ) -> double { return f(x); };
  struct R33 final : public Romberg {
    decltype(callf) m_f;
    R33(decltype(callf)&& ff) : m_f(std::move(ff)) {}
    double evalFunc(double x) const override { return m_f(x); }
    bool accept(unsigned lvl, double, double,double,double) const override { return lvl>4; }
  };
  return R33(std::move(callf)).integrate(a,b);
}

template <class Func>
inline double NCrystal::integrateRombergFlex(Func&& f, double a, double b, double prec, unsigned minlvl, unsigned maxlvl )
{
  auto callf = [&f]( double x ) -> double { return f(x); };
  struct RFlex final : public Romberg {
    decltype(callf) m_f;
    double m_prec;
    unsigned m_minlvl;
    unsigned m_maxlvl;
    RFlex(decltype(callf)&& ff, double pp,unsigned minl, unsigned maxl) : m_f(std::move(ff)), m_prec(pp), m_minlvl(minl), m_maxlvl(maxl) {}
    double evalFunc(double x) const override { return m_f(x); }
    bool accept(unsigned level, double prev_est, double est, double, double) const override
    {
      return level>=m_minlvl && (level>=m_maxlvl || floateq(prev_est,est,m_prec,0.0));
    }
  };
  nc_assert(maxlvl>=minlvl);
  nc_assert(minlvl>=3);
  nc_assert(prec<1.0&&prec>=0.0);
  return RFlex(std::move(callf),prec,minlvl,maxlvl).integrate(a,b);
}

template <class Func>
inline double NCrystal::findRoot2(Func&& f,double a, double b, double acc)
{
  auto callf = [&f]( double x ) -> double { return f(x); };
  struct FctWrap final : public Fct1D {
    decltype(callf) m_f;
    FctWrap(decltype(callf)&& ff) : m_f(std::move(ff)) {};
    double eval(double x) const final { return m_f(x); }
  } fwrap(std::move(callf));
  return findRoot(&fwrap,a,b,acc);
}

inline void NCrystal::vectorAppend( VectD& v1, const VectD& v2 )
{
  v1.reserve(v1.size()+v2.size());
  v1.insert( v1.end(), v2.begin(), v2.end() );
}

template<class TVector, class Func>
inline TVector NCrystal::vectorTrf(const TVector& input, const Func& f)
{
  TVector out;
  out.reserve(input.size());
  for ( const auto& e : input )
    out.emplace_back( f(e) );
  return out;
}

template <class TVector>
inline typename TVector::value_type& NCrystal::vectAt(TVector& v, typename TVector::size_type idx)
{
#ifndef NDEBUG
  return v.at(idx);
#else
  return v[idx];
#endif
}

template <class TVector>
inline const typename TVector::value_type& NCrystal::vectAt(const TVector& v, typename TVector::size_type idx)
{
#ifndef NDEBUG
  return v.at(idx);
#else
  return v[idx];
#endif
}

namespace NCRYSTAL_NAMESPACE {

  template <class T>
  inline HashValue calcHash(const T& t)
  {
    return std::hash<T>{}(t);
  }

  template <class T>
  inline void hash_combine(HashValue& seed, const T& v)
  {
    //Based on boost::hash_combine and discussions at stackoverflow. We could
    //easily pick another algorithm here:
    seed ^= calcHash(v) + 0x9e3779b9 + (seed<<6) + (seed>>2);
  }

  template <class TContainer>
  inline HashValue hashContainer(const TContainer& v)
  {
    HashValue seed(0);
    for ( const auto& e : v )
      hash_combine(seed,e);
    return seed;
  }


  inline double stable_exp( double x )
  {
    if ( x < 0.0 )
      return 1.0 / stable_exp( -x );//1 + expm1(x) when expm1(x)~=1 here has
                                    //catastrophic cancellation
    return 1.0 + stable_expm1( x );
  }


  inline double stable_tanh( double x )
  {
    //tanh(x) = expm1(2x)/(expm1(2x)+2) with no catastrophic cancellations, but
    //clamps with ncmin to avoid an inf/inf FPE (at no loss of precision):
    const double t = ncmin(1e100,stable_expm1(2.0*x));
    return t/(t+2.0);
  }

}

#endif
