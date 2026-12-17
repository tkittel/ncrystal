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

// Tests related to the generation of lists of HKL planes.

#include "NCrystal/factories/NCFactImpl.hh"
#include "NCrystal/factories/NCDataSources.hh"
#include "NCrystal/internal/utils/NCRandUtils.hh"
#include "NCrystal/internal/utils/NCMath.hh"
#include "NCrystal/internal/extd_utils/NCElasCfg.hh"
#include "NCrystal/internal/extd_utils/NCFillHKL.hh"
#include "NCrystal/internal/phys_utils/NCEqRefl.hh"
#include "NCrystal/internal/phys_utils/NCUijUtils.hh"
#include "NCrystal/internal/extd_utils/NCInfoUtils.hh"
#include "NCrystal/internal/sgsym/NCSGSymmetry.hh"
#include "NCrystal/internal/utils/NCLatticeUtils.hh"
#include "NCrystal/internal/utils/NCRotMatrix.hh"
#include "NCrystal/internal/utils/NCVector.hh"
#include "NCTestUtils/NCTestFindData.hh"
#include <fstream>
#include <iostream>
#include <map>
#include <set>
#include <sstream>

namespace NC = NCrystal;

namespace {
  //Makes a file in tests/data available under its own name:
  void registerTestDataFile( const char * name )
  {
    std::ifstream f( nctest::find_test_data( name ) );
    nc_assert_always( f.good() );
    std::ostringstream ss;
    ss << f.rdbuf();
    NC::DataSources::registerInMemoryFileData( name, ss.str() );
  }
}

////////////////////////////////////////////////////////////////////////////////
// Bragg threshold and partial HKL lists
////////////////////////////////////////////////////////////////////////////////

// Tests that Info::getBraggThreshold() and Info::hklListPartialCalc(..) work
// for all dcutoffup values, in particular those equal to the lower cutoffs
// used for partial HKL calculations internally (5, 1.5 and 0.75 Aa, which once
// lead to invalid empty-range calculations and an assertion failure), and that
// the Bragg threshold obtained without full initialisation of the HKL lists is
// the same as after a full initialisation.

namespace test_partial {

namespace {
  void checkInvalidRequests()
  {
    auto info = NC::FactImpl::createInfo( "stdlib::Al_sg225.ncmat;"
                                          "dcutoff=0.5;dcutoffup=3" );
    const double nan = std::numeric_limits<double>::quiet_NaN();
    using OD = NC::Optional<double>;
    auto isBad = [&info]( OD dl, OD du )
    {
      try {
        info->hklListPartialCalc( dl, du );
      } catch ( NC::Error::BadInput& ) {
        return true;
      }
      return false;
    };
    nc_assert_always( isBad( nan, NC::NullOpt ) );
    nc_assert_always( isBad( NC::NullOpt, nan ) );
    nc_assert_always( isBad( nan, nan ) );
    nc_assert_always( isBad( 2.0, 1.0 ) );
    //Valid requests outside [0.5,3] give empty lists:
    for ( auto dd : { NC::PairDD(4.0,5.0), NC::PairDD(0.1,0.2),
                      NC::PairDD(3.0,5.0), NC::PairDD(0.1,0.5) } ) {
      auto l = info->hklListPartialCalc( dd.first, dd.second );
      nc_assert_always( l.has_value() && l.value().empty() );
    }
    //Partial lists must be consistent with the full list:
    auto lp = info->hklListPartialCalc( 1.0 );
    std::size_t nexpect = 0;
    for ( auto& e : info->hklList() )
      if ( e.dspacing >= 1.0 )
        ++nexpect;
    nc_assert_always( lp.has_value() && lp.value().size() == nexpect );
    std::cout << "Invalid/out-of-range requests OK ("
              << nexpect << " planes with d>=1Aa)" << std::endl;
  }
}

void run()
{
  for ( auto mat : { "stdlib::Al_sg225.ncmat",
                     "stdlib::AlN_sg186_AluminumNitride.ncmat",
                     "stdlib::PbS_sg225_LeadSulfide.ncmat" } ) {
    for ( auto dcutoffup : { "5", "1.5", "0.75", "1.4",
                             "5.0000001", "4.9999999" } ) {
      std::string cfgstr = ( std::string(mat) + ";dcutoff=0.3;dcutoffup="
                             + dcutoffup );
      //Bragg threshold on fresh object (without full hkl initialisation):
      NC::clearCaches();
      auto bt_partial = NC::FactImpl::createInfo( cfgstr )->getBraggThreshold();
      //Bragg threshold after full initialisation:
      NC::clearCaches();
      auto info = NC::FactImpl::createInfo( cfgstr );
      const auto nhkl = info->hklList().size();
      auto bt_full = info->getBraggThreshold();
      nc_assert_always( bt_partial.has_value() == bt_full.has_value() );
      nc_assert_always( !bt_full.has_value()
                        || bt_partial.value().dbl() == bt_full.value().dbl() );
      std::cout << cfgstr << " : " << nhkl << " HKL groups, Bragg threshold ";
      if ( bt_full.has_value() )
        std::cout << NC::fmt( bt_full.value().dbl(), "%.10g" ) << " Aa"
                  << std::endl;
      else
        std::cout << "none" << std::endl;
      //Degenerate [d,d] ranges must give exactly the planes with that d:
      for ( double d : { 0.3, 0.75, 1.0, 1.5, 10.0 } ) {
        auto l = info->hklListPartialCalc( d, d );
        nc_assert_always( l.has_value() && l.value().empty() );
      }
      for ( auto& e : info->hklList() ) {
        std::size_t nexpect = 0;
        for ( auto& e2 : info->hklList() )
          if ( e2.dspacing == e.dspacing )
            ++nexpect;
        auto l = info->hklListPartialCalc( e.dspacing, e.dspacing );
        nc_assert_always( l.has_value() && l.value().size() == nexpect );
        for ( auto& e2 : l.value() )
          nc_assert_always( e2.dspacing == e.dspacing );
      }
    }
  }
  checkInvalidRequests();
  std::cout << "All OK" << std::endl;
}

}

////////////////////////////////////////////////////////////////////////////////
// HKL families without space group
////////////////////////////////////////////////////////////////////////////////

//Checks that grouping of HKL planes into families for crystals without space
//group does not depend on how many hkl points are buffered before being merged
//into families (FillHKLCfg::max_buffered_points), that it never splits the
//true symmetry families, and that families get the average values of their
//members.

namespace test_nosymbuffer {

namespace {
  struct Fam { unsigned mult; double d; double fsq; };
  using FamMap = std::map<std::vector<NC::HKL>,Fam>;//key: sorted hkl list

  FamMap calcNoSym( const NC::Info& info, double dcutoff, std::size_t nbuf,
                     double merge_tolerance = 1e-6 )
  {
    NC::StructureInfo si = info.getStructureInfo();
    si.spacegroup = 0;
    NC::FillHKLCfg cfg;
    cfg.dcutoff = dcutoff;
    cfg.max_buffered_points = nbuf;
    cfg.merge_tolerance = merge_tolerance;
    FamMap res;
    const auto l = NC::calculateHKLPlanes( si, info.getAtomInfos(), cfg );
    nc_assert_always( l.type() == NC::HKLInfoType::ExplicitHKLs );
    for ( auto i : NC::ncrange( l.size() ) ) {
      const NC::HKLInfo& e = l[i];
      std::vector<NC::HKL> v;
      for ( auto j : NC::ncrange( e.multiplicity / 2 ) )
        v.push_back( l.explicitHKL( i, j ) );
      nc_assert_always( 2*v.size() == e.multiplicity );
      std::sort( v.begin(), v.end() );
      nc_assert_always( e.hkl == v.front() );
      Fam f{ e.multiplicity, e.dspacing, e.fsquared };
      nc_assert_always( res.emplace( std::move(v), f ).second );
    }
    return res;
  }

  void test( const char * mat, double dcutoff )
  {
    auto info = NC::FactImpl::createInfo( std::string("stdlib::") + mat );
    const FamMap ref = calcNoSym( *info, dcutoff, 0 );
    std::size_t npts = 0;
    for ( auto& e : ref )
      npts += e.first.size();

    //Same families and values for any buffer size:
    for ( std::size_t nbuf : { std::size_t(1000), std::size_t(101),
                               std::size_t(npts), std::size_t(npts-1) } ) {
      const FamMap fm = calcNoSym( *info, dcutoff, nbuf );
      nc_assert_always( fm.size() == ref.size() );
      for ( auto& e : fm ) {
        auto it = ref.find( e.first );
        nc_assert_always( it != ref.end() );
        nc_assert_always( it->second.mult == e.second.mult );
        nc_assert_always( it->second.d == e.second.d );
        nc_assert_always( it->second.fsq == e.second.fsq );
      }
    }

    //Values must be the averages of the members (from a calculation where
    //nothing is merged):
    std::map<NC::HKL,Fam> pt2vals;
    for ( auto& e : calcNoSym( *info, dcutoff, 0, 0.0 ) ) {
      nc_assert_always( e.first.size() == 1 );
      pt2vals[e.first.front()] = e.second;
    }
    nc_assert_always( pt2vals.size() == npts );
    std::size_t nfam_varying = 0;
    for ( auto& e : ref ) {
      NC::StableSum sd, sf;
      double fmin(NC::kInfinity), fmax(-NC::kInfinity);
      for ( auto& hkl : e.first ) {
        const Fam& f = pt2vals.at( hkl );
        sd.add( f.d );
        sf.add( f.fsq );
        fmin = NC::ncmin( fmin, f.fsq );
        fmax = NC::ncmax( fmax, f.fsq );
      }
      const double n = e.first.size();
      nc_assert_always( NC::floateq( e.second.d, sd.sum() / n, 1e-15, 0.0 ) );
      nc_assert_always( NC::floateq( e.second.fsq, sf.sum() / n, 1e-15, 0.0 ) );
      nc_assert_always( e.second.fsq >= fmin && e.second.fsq <= fmax );
      if ( fmin == fmax )
        nc_assert_always( e.second.fsq == fmin );//exact if all agree
      else
        ++nfam_varying;
    }

    //Symmetry families must never be split:
    std::map<NC::HKL,const std::vector<NC::HKL>*> hkl2fam;
    for ( auto& e : ref )
      for ( auto& hkl : e.first )
        hkl2fam[hkl] = &e.first;
    const auto& si = info->getStructureInfo();
    NC::EqRefl sym( static_cast<int>(si.spacegroup) );
    std::set<NC::HKL> symfams;//representatives
    for ( auto& e : ref ) {
      for ( auto& hkl : e.first ) {
        const NC::HKL mhkl( -hkl.h, -hkl.k, -hkl.l );
        auto eqv = sym.getEquivalentReflections( hkl );
        symfams.insert( std::min( eqv.front(),
                                  sym.getEquivalentReflections( mhkl ).front() ) );
        for ( auto& h2 : eqv ) {
          //Found either directly or via the Friedel partner (-h,-k,-l):
          auto it = hkl2fam.find( h2 );
          if ( it == hkl2fam.end() )
            it = hkl2fam.find( NC::HKL( -h2.h, -h2.k, -h2.l ) );
          nc_assert_always( it != hkl2fam.end() && it->second == &e.first );
        }
      }
    }
    const std::size_t nsymfam = symfams.size();
    std::cout << mat << " (dcutoff=" << dcutoff << "): " << npts
              << " hkl points in " << ref.size() << " families ("
              << nsymfam << " symmetry families, " << nfam_varying
              << " with varying F2), OK" << std::endl;
  }
}

void run()
{
  test( "Al_sg225.ncmat", 0.2 );
  test( "GaSe_sg194_GalliumSelenide.ncmat", 0.4 );
  test( "BaO_sg225_BariumOxide.ncmat", 0.35 );
  test( "Al2O3_sg167_Corundum.ncmat", 0.5 );
  test( "UF6_sg62_UraniumHexaflouride.ncmat", 0.8 );
  std::cout << "All OK" << std::endl;
}

}

////////////////////////////////////////////////////////////////////////////////
// Range of HKL indices
////////////////////////////////////////////////////////////////////////////////

//Tests estimateHKLRange: All planes with d>=dcutoff must have indices within
//the returned range (checked by brute force for many lattices, including
//cases where d is exactly dcutoff), and the range must be tight (it is based
//on |h|<=a/d, with equality when G is parallel to the lattice vector a).

namespace test_range {

namespace {

  //Deterministic generator of values in [0,1):
  class SimpleRand {
  public:
    double generate() { return 1.0 - m_rng.generate(); }
  private:
    NC::RandXRSRImpl m_rng{ 12345 };
  };

  struct Lattice { double a, b, c, alpha, beta, gamma; };

  bool isValid( const Lattice& lt )
  {
    const double ca = std::cos( lt.alpha * NC::kDeg );
    const double cb = std::cos( lt.beta * NC::kDeg );
    const double cg = std::cos( lt.gamma * NC::kDeg );
    return 1.0 - ca*ca - cb*cb - cg*cg + 2.0*ca*cb*cg > 1e-3;
  }

  //Returns max(|h|,|k|,|l|) found by brute force:
  NC::MaxHKL check( const Lattice& lt, double dcutoff )
  {
    const auto mx = NC::estimateHKLRange( dcutoff, lt.a, lt.b, lt.c );
    //Tight (just the 0.1% safety margin on top of the exact bound):
    nc_assert_always( mx.h <= std::max( 1.0, 1.001 * lt.a / dcutoff ) + 1e-9 );
    nc_assert_always( mx.k <= std::max( 1.0, 1.001 * lt.b / dcutoff ) + 1e-9 );
    nc_assert_always( mx.l <= std::max( 1.0, 1.001 * lt.c / dcutoff ) + 1e-9 );
    nc_assert_always( mx.h + 1 > lt.a / dcutoff );
    nc_assert_always( mx.k + 1 > lt.b / dcutoff );
    nc_assert_always( mx.l + 1 > lt.c / dcutoff );
    const NC::KSqCalc rec( lt.a, lt.b, lt.c, lt.alpha * NC::kDeg,
                           lt.beta * NC::kDeg, lt.gamma * NC::kDeg );
    const int bh = 2 * mx.h + 2;
    const int bk = 2 * mx.k + 2;
    const int bl = 2 * mx.l + 2;
    NC::MaxHKL found{ 0, 0, 0 };
    for ( int h = -bh; h <= bh; ++h ) {
      for ( int k = -bk; k <= bk; ++k ) {
        for ( int l = -bl; l <= bl; ++l ) {
          if ( !h && !k && !l )
            continue;
          //Allow for rounding errors in the d-spacing calculation:
          if ( rec.dspacing( h, k, l ) < dcutoff * ( 1.0 - 1e-12 ) )
            continue;
          nc_assert_always( std::abs(h) <= mx.h );
          nc_assert_always( std::abs(k) <= mx.k );
          nc_assert_always( std::abs(l) <= mx.l );
          found.h = std::max( found.h, std::abs(h) );
          found.k = std::max( found.k, std::abs(k) );
          found.l = std::max( found.l, std::abs(l) );
        }
      }
    }
    return found;
  }

  //The analytic basis: rows of the lattice matrix (mapping G/2pi to hkl) are
  //the lattice vectors, with lengths a, b and c:
  void checkAnalyticBasis( const Lattice& lt )
  {
    const auto lat = NC::getLatticeRot( lt.a, lt.b, lt.c, lt.alpha * NC::kDeg,
                                        lt.beta * NC::kDeg, lt.gamma * NC::kDeg );
    const auto rec = NC::getReciprocalLatticeRot( lt.a, lt.b, lt.c,
                                                  lt.alpha * NC::kDeg,
                                                  lt.beta * NC::kDeg,
                                                  lt.gamma * NC::kDeg );
    const double len[3] = { lt.a, lt.b, lt.c };
    for ( auto i : NC::ncrange( 3 ) ) {
      //Row i of lat is its product with the unit vector along axis i:
      NC::Vector e( i==0 ? 1.0 : 0.0, i==1 ? 1.0 : 0.0, i==2 ? 1.0 : 0.0 );
      NC::Vector row( 0.0, 0.0, 0.0 );
      for ( auto j : NC::ncrange( 3 ) ) {
        NC::Vector ej( j==0 ? 1.0 : 0.0, j==1 ? 1.0 : 0.0, j==2 ? 1.0 : 0.0 );
        row[j] = e.dot( lat * ej );
      }
      nc_assert_always( NC::floateq( row.mag(), len[i], 1e-12, 0.0 ) );
    }
    //And lat maps G/2pi back to hkl:
    for ( auto& hkl : { NC::Vector(1,0,0), NC::Vector(2,-3,5),
                        NC::Vector(-7,1,4) } ) {
      NC::Vector back = lat * ( rec * hkl );
      back *= ( 1.0 / NC::k2Pi );
      for ( auto j : NC::ncrange( 3 ) )
        nc_assert_always( NC::floateq( back[j], hkl[j], 1e-12, 1e-12 ) );
    }
  }
}

void run()
{
  //Special lattices, with dcutoff giving exact integer ratios (so planes with
  //d exactly equal to dcutoff exist):
  const Lattice special[] = {
    { 4.0, 4.0, 4.0, 90.0, 90.0, 90.0 },//cubic
    { 3.0, 3.0, 5.0, 90.0, 90.0, 120.0 },//hexagonal
    { 5.0, 5.0, 5.0, 70.0, 70.0, 70.0 },//rhombohedral axes
    { 4.0, 6.0, 5.0, 90.0, 105.0, 90.0 },//monoclinic
    { 4.0, 5.0, 6.0, 80.0, 95.0, 110.0 },//triclinic
    { 3.0, 3.0, 40.0, 90.0, 90.0, 90.0 },//long c-axis
  };
  for ( auto& lt : special ) {
    checkAnalyticBasis( lt );
    for ( double dcut : { 1.0, 0.5, 0.25, 0.8, 0.123 } ) {
      if ( lt.c / dcut > 60 )
        continue;//keep brute force fast
      auto mx = NC::estimateHKLRange( dcut, lt.a, lt.b, lt.c );
      auto found = check( lt, dcut );
      std::cout << "a,b,c=" << lt.a << "," << lt.b << "," << lt.c
                << " angles=" << lt.alpha << "," << lt.beta << ","
                << lt.gamma << " dcutoff=" << dcut << " : range=("
                << mx.h << "," << mx.k << "," << mx.l << "), max found=("
                << found.h << "," << found.k << "," << found.l << ")"
                << std::endl;
    }
  }

  //Many random lattices:
  SimpleRand rng;
  unsigned ntested = 0;
  while ( ntested < 200 ) {
    Lattice lt{ 2.0 + 8.0 * rng.generate(), 2.0 + 8.0 * rng.generate(),
                2.0 + 8.0 * rng.generate(), 50.0 + 80.0 * rng.generate(),
                50.0 + 80.0 * rng.generate(), 50.0 + 80.0 * rng.generate() };
    if ( !isValid( lt ) )
      continue;
    ++ntested;
    checkAnalyticBasis( lt );
    check( lt, 0.4 + 0.8 * rng.generate() );
  }
  std::cout << "Checked " << ntested << " random lattices" << std::endl;

  //Minimum value is 1, and huge values are capped:
  auto m1 = NC::estimateHKLRange( 100.0, 3.0, 4.0, 5.0 );
  nc_assert_always( m1.h == 1 && m1.k == 1 && m1.l == 1 );
  auto m2 = NC::estimateHKLRange( 1e-300, 3.0, 4.0, 5.0 );
  nc_assert_always( m2.h == std::numeric_limits<int>::max() );
  std::cout << "All OK" << std::endl;
}

}

////////////////////////////////////////////////////////////////////////////////
// KSqCalc
////////////////////////////////////////////////////////////////////////////////

//Checks that KSqCalc agrees with the reciprocal lattice matrix, and that
//planes whose |k|^2 are equal by the symmetry of the cell get bit-identical
//values (cubic 333/511, hexagonal 700/530, index permutations and sign flips
//along equal axes, ...).

namespace test_ksqcalc {

  using test_range::Lattice;

  double ksqMatrix( const Lattice& lt, int h, int k, int l )
  {
    const auto rec = NC::getReciprocalLatticeRot( lt.a, lt.b, lt.c,
                                                  lt.alpha * NC::kDeg,
                                                  lt.beta * NC::kDeg,
                                                  lt.gamma * NC::kDeg );
    return ( rec * NC::Vector( h, k, l ) ).mag2();
  }

  void run()
  {
    struct Case { Lattice lt; const char * descr; };
    const Case cases[] = {
      { { 4.0, 4.0, 4.0, 90.0, 90.0, 90.0 }, "cubic" },
      { { 4.0, 4.0, 5.0, 90.0, 90.0, 90.0 }, "tetragonal" },
      { { 4.0, 5.0, 4.0, 90.0, 90.0, 90.0 }, "tetragonal with a=c (odd setting)" },
      { { 4.0, 5.0, 6.0, 90.0, 90.0, 90.0 }, "orthorhombic" },
      { { 3.0, 3.0, 5.0, 90.0, 90.0, 120.0 }, "hexagonal" },
      { { 5.0, 5.0, 5.0, 70.0, 70.0, 70.0 }, "rhombohedral axes" },
      { { 4.0, 6.0, 5.0, 90.0, 105.0, 90.0 }, "monoclinic" },
      { { 4.0, 5.0, 6.0, 80.0, 95.0, 110.0 }, "triclinic" },
    };
    for ( auto& c : cases ) {
      const auto& lt = c.lt;
      const NC::KSqCalc calc( lt.a, lt.b, lt.c, lt.alpha * NC::kDeg,
                              lt.beta * NC::kDeg, lt.gamma * NC::kDeg );
      //Agreement with the matrix route (all |h|,|k|,|l| <= 8):
      double maxreldiff = 0.0;
      for ( int h = -8; h <= 8; ++h )
        for ( int k = -8; k <= 8; ++k )
          for ( int l = -8; l <= 8; ++l ) {
            if ( !h && !k && !l )
              continue;
            const double v1 = calc.ksq( h, k, l ), v2 = ksqMatrix( lt, h, k, l );
            maxreldiff = NC::ncmax( maxreldiff, NC::ncabs( v1 - v2 ) / v2 );
          }
      nc_assert_always( maxreldiff < 4e-15 );
      //Bit-identical values where the cell symmetry implies equality. The
      //axes with equal lengths (and 90 degree angles) can be permuted and
      //flipped, and for the orthogonal/hexagonal/rhombohedral cases all
      //planes with the same integer invariants agree:
      unsigned nchecked = 0;
      auto same = [&]( int h1, int k1, int l1, int h2, int k2, int l2 )
      {
        nc_assert_always( calc.ksq( h1, k1, l1 ) == calc.ksq( h2, k2, l2 ) );
        ++nchecked;
      };
      const bool orth = ( lt.alpha == 90.0 && lt.beta == 90.0 && lt.gamma == 90.0 );
      for ( int h = -6; h <= 6; ++h )
        for ( int k = -6; k <= 6; ++k )
          for ( int l = -6; l <= 6; ++l ) {
            same( h, k, l, -h, -k, -l );//Friedel
            if ( orth ) {
              same( h, k, l, -h, k, l );
              same( h, k, l, h, -k, l );
              if ( lt.a == lt.b )
                same( h, k, l, k, h, l );
              if ( lt.a == lt.c )
                same( h, k, l, l, k, h );
              if ( lt.b == lt.c )
                same( h, k, l, h, l, k );
            }
            if ( lt.gamma == 120.0 ) {
              same( h, k, l, k, h, l );
              same( h, k, l, -h-k, k, l );//(hexagonal: h^2+hk+k^2 invariant)
            }
            if ( lt.alpha == lt.beta && lt.beta == lt.gamma && lt.a == lt.b
                 && lt.b == lt.c ) {
              same( h, k, l, k, l, h );
              same( h, k, l, l, h, k );
            }
          }
      if ( lt.a == lt.b && lt.b == lt.c && orth ) {
        same( 3, 3, 3, 5, 1, 1 );
        same( 3, 3, 3, 1, 5, 1 );
      }
      if ( lt.gamma == 120.0 ) {
        same( 7, 0, 0, 5, 3, 0 );
        same( 7, 0, 1, 3, 5, 1 );
      }
      std::cout << c.descr << ": max rel diff vs matrix < 4e-15"
                << ", bit-identical pairs checked: " << nchecked << std::endl;
    }
    std::cout << "All OK" << std::endl;
  }
}

////////////////////////////////////////////////////////////////////////////////
// Symmetry self-check
////////////////////////////////////////////////////////////////////////////////

//The hkl calculation with space group checks that the |F|^2 values of planes
//equivalent by the space group agree, so a structure claimed to have a higher
//symmetry than it has is an error. Here corundum (R-3c in hexagonal axes) is
//claimed to be in P6/mmm (191), with the same cell:

namespace test_symselfcheck {

void run()
{
  auto info = NC::FactImpl::createInfo( "stdlib::Al2O3_sg167_Corundum.ncmat" );
  NC::StructureInfo si = info->getStructureInfo();
  si.spacegroup = 191;
  si.spacegroup_setting = NC::NullOpt;
  NC::FillHKLCfg cfg;
  cfg.dcutoff = 0.5;
  std::string msg;
  try {
    NC::calculateHKLPlanes( si, info->getAtomInfos(), cfg );
  } catch ( NC::Error::BadInput& e ) {
    msg = e.what();
  }
  nc_assert_always( !msg.empty() );
  std::cout << "BadInput: " << msg << std::endl;
}

}

////////////////////////////////////////////////////////////////////////////////
// Structure factors
////////////////////////////////////////////////////////////////////////////////

// Tests the |F|^2 values of HKL lists against a direct calculation from the
// atoms of the Info object (sum over all positions with std::sin/std::cos),
// for a large P1 cell (where |F|^2 is calculated for all hkl points, mostly
// by stepping along rows of l) and for a few materials with symmetry.

namespace test_fsq {

namespace {
  //Direct |F|^2 calculation for an HKL plane. With uij, the Debye-Waller
  //factor of each position is exp(-2pi^2 h^T Ustar h), with Ustar mapped
  //from its site (positions are stored site by site):
  double directFSq( const NC::Info& info, const NC::HKLInfo& e )
  {
    namespace UU = NC::UijUtils;
    const auto& si = info.getStructureInfo();
    const auto metric = UU::cellMetric( si.lattice_a, si.lattice_b,
                                        si.lattice_c, si.alpha, si.beta,
                                        si.gamma );
    const auto& sym = NC::SGSymmetry::get(
      NC::InfoUtils::getSpaceGroupFromStructureInfo( si ) );
    const std::array<double,3> h{ double( e.hkl.h ), double( e.hkl.k ),
                                  double( e.hkl.l ) };
    const double ksq = NC::ncsquare( NC::k2Pi / e.dspacing );
    double re = 0.0, im = 0.0;
    for ( auto& ai : info.getAtomInfos() ) {
      const double b = ai.atomData().coherentScatLen() * ai.occupancy();
      const auto& sites = ai.sites();
      const bool aniso = !sites.empty() && sites.front().uij.has_value();
      std::size_t isite = 0, nleft = aniso ? sites.front().multiplicity : 0;
      for ( auto& p : ai.unitCellPositions() ) {
        double dw = std::exp( -0.5 * ksq * ai.msd().value() );
        if ( aniso ) {
          if ( nleft == 0 )
            nleft = sites.at( ++isite ).multiplicity;
          --nleft;
          const auto& site = sites.at( isite );
          const auto us = UU::convertUstdToUstar(
            UU::mapUstdToPosition( sym, metric,
                                   site.position.as<NC::Vector>(),
                                   p.as<NC::Vector>(), site.uij.value() ),
            metric );
          const double hUh = ( us[0]*h[0]*h[0] + us[1]*h[1]*h[1]
                               + us[2]*h[2]*h[2] + 2.0 * ( us[3]*h[0]*h[1]
                                                          + us[4]*h[0]*h[2]
                                                          + us[5]*h[1]*h[2] ) );
          dw = std::exp( -2.0 * NC::kPiSq * hUh );
        }
        const double phase = NC::k2Pi * ( e.hkl.h * p[0] + e.hkl.k * p[1]
                                          + e.hkl.l * p[2] );
        re += b * dw * std::cos( phase );
        im += b * dw * std::sin( phase );
      }
    }
    return re*re + im*im;
  }

  void test( const char * cfgstr )
  {
    auto info = NC::FactImpl::createInfo( cfgstr );
    //Practically no cut on weak planes (except the floor at 1e-8*sum(b^2),
    //below which planes are only rounding noise), each plane checked
    //relative to itself:
    NC::FillHKLCfg cfg;
    cfg.dcutoff = info->hklDLower();
    cfg.fsqcut_fraction = 1e-300;
    const auto hkllist = NC::calculateHKLPlanes( info->getStructureInfo(),
                                                 info->getAtomInfos(), cfg );
    nc_assert_always( !hkllist.empty() );
    double maxrel = 0.0;
    for ( auto& e : hkllist ) {
      const double f2 = directFSq( *info, e );
      nc_assert_always( f2 > 0.0 );
      maxrel = NC::ncmax( maxrel, NC::ncabs( e.fsquared - f2 ) / f2 );
    }
    std::cout << cfgstr << ": " << hkllist.size() << " planes, |F|^2 as"
              << " calculated directly: "
              << ( maxrel <= 1e-9 ? "yes" : "NO" ) << std::endl;
    nc_assert_always( maxrel <= 1e-9 );
  }

  //NCMAT data with a P1 cell of n atoms at pseudo-random positions:
  std::string p1Data( unsigned n )
  {
    std::ostringstream ss;
    ss << "NCMAT v7\n@CELL\n  lengths 9.1 10.3 11.7\n  angles 85 95 100\n"
       << "@SPACEGROUP\n  1\n@ATOMPOSITIONS\n";
    std::uint64_t state = 12345;
    auto rand01 = [&state]()
    {
      state = state * 6364136223846793005ULL + 1442695040888963407ULL;
      return double( state >> 11 ) * ( 1.0 / 9007199254740992.0 );
    };
    for ( unsigned i = 0; i < n; ++i ) {
      const char * el = ( i % 3 ? "O" : "Al" );
      const double x = rand01(), y = rand01(), z = rand01();
      ss << "  " << el << " " << NC::fmt( x ) << " " << NC::fmt( y ) << " "
         << NC::fmt( z ) << "\n";
    }
    ss << "@DEBYETEMPERATURE\n  Al 410\n  O 600\n";
    return ss.str();
  }

  //The final |F|^2 cut omits planes carrying at most the given fraction of
  //sum(mult*d*|F|^2), compared to a list without any cut (and usually not
  //much less, as the threshold is a bin edge with 4 bins per factor 2):
  void testCut( const char * cfgstr, double fraction, bool dropsg = false )
  {
    auto info = NC::FactImpl::createInfo( cfgstr );
    NC::StructureInfo si = info->getStructureInfo();
    if ( dropsg )
      si.spacegroup = 0;
    NC::FillHKLCfg cfg;
    cfg.dcutoff = info->hklDLower();
    cfg.fsqcut_fraction = 0.0;
    auto sum = []( const NC::HKLList& l )
    {
      double s = 0.0;
      for ( auto& e : l )
        s += e.multiplicity * e.dspacing * e.fsquared;
      return s;
    };
    const auto lall = NC::calculateHKLPlanes( si, info->getAtomInfos(), cfg );
    cfg.fsqcut_fraction = fraction;
    const auto lcut = NC::calculateHKLPlanes( si, info->getAtomInfos(), cfg );
    const double omitted = 1.0 - sum( lcut ) / sum( lall );
    std::cout << cfgstr << ( dropsg ? " (without space group)" : "" )
              << " fraction=" << fraction << ": " << lcut.size() << " of "
              << lall.size() << " planes kept, omitted/fraction="
              << NC::fmt( omitted / fraction, "%.2f" ) << std::endl;
    nc_assert_always( omitted <= fraction && omitted > 0.25 * fraction );
  }

  void run()
  {
    testCut( "stdlib::Y3Al5O12_sg230_YAG.ncmat;dcutoff=0.15", 1e-3 );
    testCut( "stdlib::Y3Al5O12_sg230_YAG.ncmat;dcutoff=0.15", 1e-5 );
    testCut( "stdlib::CaSiO3_sg2_Wollastonite.ncmat;dcutoff=0.3", 1e-4 );
    testCut( "stdlib::Al2O3_sg167_Corundum.ncmat;dcutoff=0.25", 1e-4, true );
    NC::DataSources::registerInMemoryFileData( "fillhkl_p1.ncmat",
                                               p1Data( 60 ) );
    test( "fillhkl_p1.ncmat;dcutoff=0.8" );
    test( "stdlib::Al2O3_sg167_Corundum.ncmat;dcutoff=0.4" );
    test( "stdlib::SiO2-alpha_sg154_AlphaQuartz.ncmat;dcutoff=0.4" );
    test( "uij_AlphaQuartz.ncmat;dcutoff=0.4" );
    test( "stdlib::UO2_sg225_UraniumDioxide.ncmat;dcutoff=0.3" );
    test( "stdlib::C_sg194_pyrolytic_graphite.ncmat;dcutoff=0.3" );
  }
}

}

////////////////////////////////////////////////////////////////////////////////
// Estimated size and cost of HKL lists

namespace test_estimate {

  //The estimated number of families should not be much lower than the
  //actual one (it can be somewhat lower for high symmetry, where reflections
  //on symmetry elements have lower multiplicities), and for large cells not
  //much higher either:
  void test( const char * cfgstr, double maxratio, bool dropsg = false )
  {
    auto info = NC::FactImpl::createInfo( cfgstr );
    NC::StructureInfo si = info->getStructureInfo();
    if ( dropsg )
      si.spacegroup = 0;
    NC::FillHKLCfg cfg;
    cfg.dcutoff = info->hklDLower();
    const auto l = NC::calculateHKLPlanes( si, info->getAtomInfos(), cfg );
    const auto est = NC::estimateHKLList( si, cfg.dcutoff );
    const double ratio = est.nfamilies / static_cast<double>( l.size() );
    std::cout << cfgstr << ( dropsg ? " (without space group)" : "" )
              << ": " << l.size() << " families, estimated "
              << std::lround( est.nfamilies ) << " ("
              << std::lround( est.bytes ) << " bytes, "
              << std::lround( 1e6 * est.seconds ) << " microseconds)"
              << std::endl;
    nc_assert_always( ratio > 0.8 && ratio < maxratio );
  }

  //Lists exceeding the memory limit while filling are refused (without
  //space group, the explicit members count too). The limit applies before
  //the final |F|^2 cut, so half the size of the final list must fail:
  void testLimit( const char * cfgstr, bool dropsg )
  {
    auto info = NC::FactImpl::createInfo( cfgstr );
    NC::StructureInfo si = info->getStructureInfo();
    if ( dropsg )
      si.spacegroup = 0;
    NC::FillHKLCfg cfg;
    cfg.dcutoff = info->hklDLower();
    const auto l = NC::calculateHKLPlanes( si, info->getAtomInfos(), cfg );
    std::size_t nmembers = 0;
    if ( dropsg )
      for ( auto i : NC::ncrange( l.size() ) )
        nmembers += l[i].multiplicity / 2;
    cfg.max_bytes = 0.5 * ( 48.0 * l.size() + 16.0 * nmembers );
    bool caught = false;
    try {
      NC::calculateHKLPlanes( si, info->getAtomInfos(), cfg );
    } catch ( NC::Error::CalcError& e ) {
      caught = true;
      std::cout << cfgstr << ( dropsg ? " (without space group)" : "" )
                << ", limit " << cfg.max_bytes << " bytes: "
                << e.what() << std::endl;
    }
    nc_assert_always( caught );
  }

  void run()
  {
    testLimit( "stdlib::Al2O3_sg167_Corundum.ncmat;dcutoff=0.5", false );
    testLimit( "stdlib::Al2O3_sg167_Corundum.ncmat;dcutoff=0.5", true );
    test( "fillhkl_p1.ncmat;dcutoff=0.8", 1.05 );
    test( "stdlib::Y2O3_sg206_Yttrium_Oxide.ncmat;dcutoff=0.2", 1.2 );
    test( "stdlib::Y3Al5O12_sg230_YAG.ncmat;dcutoff=0.2", 1.6 );
    test( "stdlib::Lu2SiO5_sg15.ncmat;dcutoff=0.2", 1.6 );
    test( "stdlib::CaSiO3_sg2_Wollastonite.ncmat;dcutoff=0.25", 1.2 );
    test( "stdlib::MgAl2O4_sg227_MAS.ncmat;dcutoff=0.2", 1.6 );
    test( "stdlib::Al_sg225.ncmat;dcutoff=0.1", 100.0 );
    test( "stdlib::Al2O3_sg167_Corundum.ncmat;dcutoff=0.3", 1.6 );
    test( "stdlib::Al2O3_sg167_Corundum.ncmat;dcutoff=0.3", 30.0, true );
  }
}

////////////////////////////////////////////////////////////////////////////////
// Estimated omitted Bragg fraction for a given dcutoff

namespace test_omittedbragg {

  //Fraction of sum(mult*d*fsquared) (the short wavelength limit of the Bragg
  //cross section) carried by planes with d<dcutoff, from a list going much
  //further down:
  double actualFraction( const NC::Info& info, double dcutoff )
  {
    NC::FillHKLCfg cfg;
    cfg.dcutoff = 0.5 * dcutoff;
    double all = 0.0, omitted = 0.0;
    for ( auto& e : NC::calculateHKLPlanes( info.getStructureInfo(),
                                            info.getAtomInfos(), cfg ) ) {
      const double c = e.multiplicity * e.dspacing * e.fsquared;
      all += c;
      if ( e.dspacing < dcutoff )
        omitted += c;
    }
    return omitted / all;
  }

  void test( const char * cfgstr )
  {
    auto info = NC::FactImpl::createInfo( cfgstr );
    for ( double eps : { 1e-2, 1e-3 } ) {
      const auto& atoms = info->getAtomInfos();
      const double dc = NC::dcutoffForOmittedBraggFraction( atoms, eps );
      nc_assert_always( NC::floateq( NC::omittedBraggFraction( atoms, dc ),
                                     eps, 1e-6, 0.0 ) );
      const double ratio = actualFraction( *info, dc ) / eps;
      std::cout << cfgstr << ": eps=" << eps << " -> dcutoff="
                << std::lround( 1000 * dc ) << "mAa (actual/eps="
                << 0.1 * std::lround( 10 * ratio ) << ")" << std::endl;
      nc_assert_always( ratio > 0.5 && ratio < 1.25 );
    }
  }

  void run()
  {
    //GaN with uij stretched along c (so the smallest principal msd is half
    //the msd), as a more extreme version of the stdlib file:
    std::string text = NC::FactImpl::createTextData(
      "stdlib::GaN_sg186_GalliumNitride.ncmat" )->rawDataCopy();
    auto addUij = [&text]( const char * line )
    {
      const std::string l( line );
      const auto pos = text.find( l + "\n" );
      nc_assert_always( pos != std::string::npos );
      text.insert( pos + l.size(), " uij 1 1 4 0.5 0 0" );
    };
    addUij( "  Ga 1/3 2/3 1/2" );
    addUij( "  N 1/3 2/3 7/8" );
    NC::DataSources::registerInMemoryFileData( "fillhkl_ganuij.ncmat",
                                               std::move( text ) );
    test( "stdlib::Al_sg225.ncmat" );
    test( "stdlib::C_sg227_Diamond.ncmat" );
    test( "stdlib::Y3Al5O12_sg230_YAG.ncmat" );
    test( "stdlib::GaN_sg186_GalliumNitride.ncmat" );
    //Atoms with very different msd (H and Ca):
    test( "stdlib::CaO2H2_sg164_CalciumHydroxide.ncmat" );
    test( "stdlib::CaH2_sg62_CalciumHydride.ncmat" );
    test( "fillhkl_ganuij.ncmat" );
    //Stdlib files with uij added:
    test( "uij_YAG.ncmat" );
    test( "uij_CalciumHydroxide.ncmat" );
    test( "uij_AlphaQuartz.ncmat" );
  }
}

////////////////////////////////////////////////////////////////////////////////
// Automatic dcutoff and elaslux

namespace test_elaslux {

  void testLevels( const char * cfgstr )
  {
    std::ostringstream ss;
    ss << cfgstr << ":";
    for ( int lux = 0; lux <= 6; ++lux ) {
      auto info = NC::FactImpl::createInfo( std::string( cfgstr )
                                            + ";elaslux="
                                            + std::to_string( lux ) );
      ss << " " << info->hklDLower();
    }
    std::cout << ss.str() << std::endl;
  }

  void testCfgLadder()
  {
    //Each level is more precise, and allows at least as much time and memory:
    for ( int lux = 1; lux <= 6; ++lux ) {
      const auto a = NC::ElasCfg::createConfig( lux - 1 );
      const auto b = NC::ElasCfg::createConfig( lux );
      nc_assert_always( b.dcutoff_min < a.dcutoff_min );
      nc_assert_always( b.max_omitted_fraction < a.max_omitted_fraction );
      nc_assert_always( b.fsqcut_fraction < a.fsqcut_fraction );
      nc_assert_always( b.soft_seconds > a.soft_seconds );
      nc_assert_always( b.hard_seconds > a.hard_seconds );
      nc_assert_always( b.soft_bytes > a.soft_bytes );
      nc_assert_always( b.hard_bytes >= a.hard_bytes );
      nc_assert_always( b.soft_seconds <= b.hard_seconds );
      nc_assert_always( b.soft_bytes <= b.hard_bytes );
    }
    const NC::ElasCfg::Cfg defcfg;
    const auto cfg3 = NC::ElasCfg::createConfig( 3 );
    nc_assert_always( defcfg.dcutoff_min == cfg3.dcutoff_min
                      && defcfg.max_omitted_fraction == cfg3.max_omitted_fraction
                      && defcfg.soft_seconds == cfg3.soft_seconds
                      && defcfg.soft_bytes == cfg3.soft_bytes
                      && defcfg.hard_seconds == cfg3.hard_seconds
                      && defcfg.hard_bytes == cfg3.hard_bytes
                      && defcfg.fsqcut_fraction == cfg3.fsqcut_fraction );
  }

  void run()
  {
    testCfgLadder();
    NC::DataSources::registerInMemoryFileData( "fillhkl_p1large.ncmat",
                                               test_fsq::p1Data( 800 ) );
    testLevels( "stdlib::Al_sg225.ncmat" );
    testLevels( "stdlib::Y3Al5O12_sg230_YAG.ncmat" );
    testLevels( "stdlib::CaSiO3_sg2_Wollastonite.ncmat;dcutoff=0" );
    testLevels( "fillhkl_p1large.ncmat" );
    //Explicit dcutoff values are subject to the memory limit of the level
    //(for a cell with many strong planes, as atoms are at random positions
    //and the Debye-Waller factors are not too small at this dcutoff):
    std::string huge = test_fsq::p1Data( 800 );
    const std::string lengths = "lengths 9.1 10.3 11.7";
    const auto pos = huge.find( lengths );
    nc_assert_always( pos != std::string::npos );
    huge.replace( pos, lengths.size(), "lengths 27.3 30.9 35.1" );
    NC::DataSources::registerInMemoryFileData( "fillhkl_p1huge.ncmat",
                                               std::move( huge ) );
    auto info = NC::FactImpl::createInfo( "fillhkl_p1huge.ncmat"
                                          ";elaslux=0;dcutoff=0.5" );
    bool caught = false;
    try {
      info->hklList();
    } catch ( NC::Error::CalcError& e ) {
      caught = true;
      std::cout << "Huge cell with elaslux=0 and dcutoff=0.5: " << e.what()
                << std::endl;
    }
    nc_assert_always( caught );
  }
}

int main()
{
  for ( auto fn : { "uij_YAG.ncmat", "uij_CalciumHydroxide.ncmat",
                    "uij_AlphaQuartz.ncmat" } )
    registerTestDataFile( fn );
  std::cout << "==== Bragg threshold and partial HKL lists ====" << std::endl;
  test_partial::run();
  std::cout << "==== HKL families without space group ====" << std::endl;
  test_nosymbuffer::run();
  std::cout << "==== Range of HKL indices ====" << std::endl;
  test_range::run();
  std::cout << "==== KSqCalc ====" << std::endl;
  test_ksqcalc::run();
  std::cout << "==== Symmetry self-check ====" << std::endl;
  test_symselfcheck::run();
  std::cout << "==== Structure factors ====" << std::endl;
  test_fsq::run();
  std::cout << "==== Estimated size and cost ====" << std::endl;
  test_estimate::run();
  std::cout << "==== Estimated omitted Bragg fraction ====" << std::endl;
  test_omittedbragg::run();
  std::cout << "==== Automatic dcutoff and elaslux ====" << std::endl;
  test_elaslux::run();
  return 0;
}
