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

#include "NCrystal/internal/utils/NCMath.hh"
#include "NCrystal/internal/vdos/NCVDOSUtils.hh"
#include "NCrystal/internal/vdos/NCVDOSCfg.hh"
#include "NCrystal/internal/phys_utils/NCKinUtils.hh"
#include "NCrystal/internal/utils/NCStrView.hh"
#include <iostream>

namespace NC=NCrystal;

#define REQUIRE(x) nc_assert_always(x)
#define REQUIREFLTEQ(x, y) nc_assert_always(::NC::floateq((x), (y)))

namespace {

  void prtgrid(NC::Span<const double> g, const char * fmtstr = nullptr )
  {
    //fmtstr: e.g. "%.14g" for computed values (hiding libm differences).
    std::cout<<"[";
    bool first = true;
    for (auto e : g) {
      if (first)
        first = false;
      else
        std::cout<<", ";
      std::cout<<NC::fmt(e,fmtstr);
    }
    std::cout<<"]";
  }

  void testfindABExtentWithinKB()
  {
    using NC::Optional;
    using NC::PairDD;
    using NC::Rectangle;
    using NC::VDOS::findABExtentWithinKB;
    using NC::floateq;
    using NC::VectD;
    using NC::ncmax;

    std::size_t nchecks = 0;

    const auto check = [&nchecks](PairDD ar, PairDD br, double e,
                                  PairDD expectedA, PairDD expectedB) {
      ++nchecks;
      const auto r = findABExtentWithinKB( Rectangle(ar,br),NC::EDivKT{e} );

      REQUIRE(!r.isEmpty());

      REQUIREFLTEQ(r.x0(), expectedA.first);
      REQUIREFLTEQ(r.x1(), expectedA.second);
      REQUIREFLTEQ(r.y0(), expectedB.first);
      REQUIREFLTEQ(r.y1(), expectedB.second);
    };

    const auto checkEmpty = [&nchecks](PairDD ar, PairDD br, double e) {
      ++nchecks;
      const auto r = findABExtentWithinKB( Rectangle(ar,br),NC::EDivKT{e} );
      REQUIRE(r.isEmpty());
    };
    // Basic unrestricted intersection.
    check( {0.0, 10.0}, {-10.0, 10.0}, 1.0,{0.0, 10.0},{-1.0, 10.0});
    // Rectangle completely inside the phase-space region.
    check({2.0, 3.0},{0.0, 1.0},1.0,{2.0, 3.0},{0.0, 1.0});
    // Minimum beta is controlled by the phase-space vertex.
    check({0.0, 10.0},{-10.0, 10.0},2.0,{0.0, 10.0},{-2.0, 10.0});

    // Both alpha limits are defined by beta boundaries.
    {
      check({0.0, 10.0},{-10.0, -1.0},2.0,
            {3.0 - 2.0 * std::sqrt(2.0), 3.0 + 2.0 * std::sqrt(2.0)},
            {-2.0, -1.0});
    }

    // Positive lower beta boundary defines the lower alpha limit.
    {
      check({0.0, 100.0},{3.0, 4.0},2.0,
            {7.0 - 2.0 * std::sqrt(10.0),8.0 + 4.0 * std::sqrt(3.0)},
            {3.0, 4.0});
    }

    // No intersection: beta is entirely above the upper phase boundary.
    checkEmpty({0.0, 1.0e-4},{10.0, 11.0},1.0);

    // No positive-area intersection: only the endpoint
    // (alpha,beta) = (e,-e) is touched.
    checkEmpty({0.0, 2.0},{-2.0, -1.0},1.0);

    // No positive-area intersection when beta1 <= -e.
    checkEmpty({0.0, 10.0},{-3.0, -2.0},2.0);

    // Alpha range cuts off the feasible region.
    checkEmpty({0.0, 0.1},{1.0, 2.0},1.0);

    // Lower-alpha-root cancellation test.  The expected root is
    // approximately b0^2/(4*e), while the direct expression
    // sqrt(e+b0)-sqrt(e) would lose substantial precision.
    {
      ++nchecks;
      const double e = 1.0;
      const double b0 = 1.0e-10;
      const double b1 = 2.0e-10;
      const double expectedLo = b0 * b0 / 4.0;

      const auto r = findABExtentWithinKB( {0.0, 1.0, b0, b1},
                                           NC::EDivKT{e} );

      REQUIRE(!r.isEmpty());
      REQUIRE(floateq(r.x0(), expectedLo,1.0e-6, 1.0e-30));
      REQUIRE(floateq(r.x1(), 1.0, 1.0e-6, 1.0e-14));
      REQUIRE(floateq(r.y0(), b0, 1.0e-6, 1.0e-20));
      REQUIRE(floateq(r.y1(), b1, 1.0e-6, 1.0e-20));
    }

    // Lower-beta cancellation test near alpha = 4*e.
    {
      ++nchecks;
      const double e = 1.0;
      const double a0 = 4.0 - 1.0e-8;
      const double a1 = 4.0 + 1.0e-8;
      const double expected =
        a0 - 2.0 * std::sqrt(a0);

      const auto r = findABExtentWithinKB( {a0, a1, -1.0, 1.0},
                                           NC::EDivKT{e} );
      REQUIRE(!r.isEmpty());
      REQUIRE(floateq(r.y0(), expected,1.0e-6, 1.0e-14));
      REQUIRE(r.y0() < 0.0);
    }

    // The exact vertex should remain numerically well behaved.
    check({1.0, 1.0 + 1.0e-6},{-1.0, 1.0},1.0,
          {1.0, 1.0 + 1.0e-6},{-1.0, 1.0});

    // Narrow intersection close to the lower phase-space boundary.
    {
      ++nchecks;
      const double e = 1.0;
      const double b = -0.999999;

      const auto r = findABExtentWithinKB( {0.0, 10.0,b, b + 1.0e-8},
                                           NC::EDivKT{e} );
      REQUIRE(!r.isEmpty());
      REQUIRE(r.x0() >= 0.0);
      REQUIRE(r.x1() > r.x0() );
      REQUIRE(r.y1() > r.y0() );
    }
    // Check that clipping by the rectangle does not alter the
    // phase-space-derived result incorrectly.
    {
      ++nchecks;
      const auto r = findABExtentWithinKB( {0.5, 2.0,-10.0, 10.0},
                                           NC::EDivKT{1.0} );
      REQUIRE(!r.isEmpty());
      REQUIREFLTEQ(r.x0(), 0.5);
      REQUIREFLTEQ(r.x1(), 2.0);
      REQUIREFLTEQ(r.y0(), -1.0);
      REQUIREFLTEQ(r.y1(),2.0 + 2.0 * std::sqrt(2.0));
    }

    // Verify the returned bounds are contained in the rectangle
    // and satisfy the closed phase-space inequalities.

    {
      const VectD es{1e-30, 0.01, 0.1, 1.0, 10.0, 17.0, 100.0, 1e50 };

      for (const double e : es) {
        ++nchecks;
        const auto r = findABExtentWithinKB( {0.0, 20.0 * e,-3.0 * e, 8.0 * e}, NC::EDivKT{e} );
        REQUIRE(!r.isEmpty());

        const PairDD ar = r.xRange();
        const PairDD br = r.yRange();
        const double tol = 1.0e-10 * ncmax(1.0, e);

        // The returned alpha extent is inside the rectangle.
        REQUIRE(ar.first >= -tol);
        REQUIRE(ar.second <= 20.0 * e + tol);

        // The returned beta extent is inside the rectangle.
        REQUIRE(br.first >= -3.0 * e - tol);
        REQUIRE(br.second <= 8.0 * e + tol);

        // Each alpha endpoint must have some beta in the rectangle
        // that is inside the closed phase-space region.
        const auto checkAlpha = [&](double alpha) {
          const double betaLo = NC::getBetaMinus(NC::EDivKT{e}, alpha);
          const double betaHi = NC::getBetaPlus(NC::EDivKT{e}, alpha);

          REQUIRE(betaLo <= 8.0 * e + tol);
          REQUIRE(betaHi >= -3.0 * e - tol);
        };

        checkAlpha(ar.first);
        checkAlpha(ar.second);

        // Each beta endpoint must have some alpha in the returned
        // alpha interval that is inside the closed phase-space region.
        const auto checkBeta = [&](double beta) {
          const auto lim = NC::getAlphaLimits(NC::EDivKT{e}, beta);
          REQUIRE(lim.first <= ar.second + tol);
          REQUIRE(lim.second >= ar.first - tol);
        };

        checkBeta(br.first);
        checkBeta(br.second);
      }
    }

    //More exact value tests:
    {
      // The rectangle covers the relevant phase-space region.
      check({0.0, 10.0},{-10.0, 10.0},1.0,{0.0, 10.0},{-1.0, 10.0});

      // The rectangle's alpha upper bound clips beta^+.
      check({0.5, 2.0},{-10.0, 10.0},1.0,
            {0.5, 2.0},{-1.0, 2.0 + 2.0 * std::sqrt(2.0)});

      // The rectangle lies entirely inside the phase-space region.
      check({2.0, 3.0},{0.0, 1.0},1.0,
            {2.0, 3.0},{0.0, 1.0});

      // Alpha = e gives the minimum beta^- value.
      check({0.0, 10.0},{-10.0, 10.0},2.0,
            {0.0, 10.0},{-2.0, 10.0});

      // Both alpha limits are determined by a negative beta interval.
      check({0.0, 10.0},{-10.0, -1.0},2.0,
            {3.0 - 2.0 * std::sqrt(2.0),3.0 + 2.0 * std::sqrt(2.0)},
            {-2.0, -1.0});

      // A positive beta lower bound determines alpha^-.
      check({0.0, 100.0},{3.0, 4.0},2.0,
            {7.0 - 2.0 * std::sqrt(10.0),8.0 + 4.0 * std::sqrt(3.0)},
            {3.0, 4.0});

      // The alpha interval starts above the phase-space vertex.
      check({5.0, 6.0},{-10.0, 10.0},1.0,
            {5.0, 6.0},{5.0 - 2.0 * std::sqrt(5.0), 10.0});

      // The alpha interval ends below alpha = e.
      check({0.0, 1.0},{-10.0, 10.0},1.0,
            {0.0, 1.0},{-1.0, 3.0});

      // A negative beta lower bound imposes no lower alpha restriction.
      check({0.0, 10.0},{-0.5, 0.5},1.0,
            {0.0,2.5 + 2.0 * std::sqrt(1.5)},{-0.5, 0.5});

      // The rectangle clips both alpha endpoints.
      check({1.0, 3.0},{-0.5, 0.5},1.0,{1.0, 3.0},{-0.5, 0.5});
      check({1.0, 10.0},{-0.5, 0.5},1.0,
            {1.0,2.5 + 2.0 * std::sqrt(1.5)},{-0.5, 0.5});
    }
    //more empty checks:
    {
      // Only a zero-area tangency at (e,-e).
      checkEmpty({0.0, 2.0},{-2.0, -1.0},1.0);

      // The beta interval is entirely above the phase-space region.
      checkEmpty({0.0, 1.0e-4},{10.0, 11.0},1.0);

      // beta1 is below the minimum possible beta value.
      checkEmpty({0.0, 10.0},{-3.0, -2.0},2.0);

      // The rectangle alpha range misses the feasible alpha range.
      checkEmpty({0.0, 0.1},{1.0, 2.0},1.0);
    }
    std::cout<<"  Finished "<<nchecks<<" test cases"<<std::endl;
  }

  void testFindABExtentVaryingTopology()
  {
    using NC::Optional;
    using NC::PairDD;
    using NC::VDOS::findABExtentWithinKB;

    std::size_t nchecks = 0;
    const auto check = [&nchecks](PairDD ar, PairDD br, double e,
                                  PairDD expectedA, PairDD expectedB) {
      ++nchecks;
      const auto r = findABExtentWithinKB( {ar, br }, NC::EDivKT{e} );

      REQUIRE(!r.isEmpty());
      REQUIREFLTEQ(r.x0(), expectedA.first);
      REQUIREFLTEQ(r.x1(), expectedA.second);
      REQUIREFLTEQ(r.y0(), expectedB.first);
      REQUIREFLTEQ(r.y1(), expectedB.second);
    };

    const auto checkEmpty = [&nchecks](PairDD ar, PairDD br, double e) {
      ++nchecks;
      const auto r = findABExtentWithinKB( {ar, br}, NC::EDivKT{e} );
      REQUIRE(r.isEmpty());
    };

    // The same fixed rectangle has different phase-space topology
    // as the vertex alpha=e moves through it.
    check({0.0, 1.0},{-10.0, 10.0},0.01,{0.0, 1.0},{-0.01, 1.2});
    check({0.0, 1.0},{-10.0, 10.0},1.0,{0.0, 1.0},{-1.0, 3.0});
    check({0.0, 1.0},{-10.0, 10.0},10.0,{0.0, 1.0},
          {1.0 - 2.0 * std::sqrt(10.0),
           1.0 + 2.0 * std::sqrt(10.0)});
    check({0.0, 1.0},{-10.0, 10.0},100.0,
          {0.0, 1.0},{-10.0, 10.0});

    // Fixed positive-beta range.  The phase-space alpha limits
    // eventually move beyond the rectangle's alpha limits.
    const auto aminus = [](double e, double b) {
      const double x = std::sqrt(e + b) - std::sqrt(e);
      return x * x;
    };
    const auto aplus = [](double e, double b) {
      const double x = std::sqrt(e + b) + std::sqrt(e);
      return x * x;
    };

    check({0.0, 1000.0},{3.0, 4.0},0.01,
          {aminus(0.01, 3.0), aplus(0.01, 4.0)},
          {3.0, 4.0});
    check({0.0, 1000.0},{3.0, 4.0},1.0,
          {aminus(1.0, 3.0), aplus(1.0, 4.0)},
          {3.0, 4.0});
    check({0.0, 1000.0},{3.0, 4.0},100.0,
          {aminus(100.0, 3.0), aplus(100.0, 4.0)},
          {3.0, 4.0});

    // The fixed alpha range clips the upper alpha boundary for
    // sufficiently large e.
    check({0.0, 100.0},{3.0, 4.0},100.0,
          {aminus(100.0, 3.0), 100.0},{3.0, 4.0});

    // A fixed rectangle changes from empty to nonempty as e grows.
    checkEmpty({0.0, 1.0},{10.0, 11.0},1.0);
    checkEmpty({0.0, 1.0},{10.0, 11.0},10.0);
    check({0.0, 1.0},{10.0, 11.0},100.0,
          {aminus(100.0, 10.0), 1.0},
          {10.0, 11.0});


    // As e increases, the upper alpha boundary moves from being
    // phase-space controlled to being rectangle controlled.

    // The phase-space upper boundary clips alpha.
    check({0.0, 10.0},{-10.0, 0.5},0.01,
          {0.0,(std::sqrt(0.51) + 0.1) *(std::sqrt(0.51) + 0.1)},
          {-0.01, 0.5});

    // The phase-space upper boundary still clips alpha.
    check({0.0, 10.0},{-10.0, 0.5},1.0,
          {0.0,(std::sqrt(1.5) + 1.0) *(std::sqrt(1.5) + 1.0)},
          {-1.0, 0.5});

    // The phase-space upper boundary has moved beyond the rectangle,
    // so the rectangle clips alpha instead.
    check({0.0, 10.0},{-10.0, 0.5},10.0,{0.0, 10.0},{-10.0, 0.5});

    // A fixed alpha interval can lie above, across, or below alpha=e.

    // The interval lies above alpha=e, so beta^- is smallest at alpha=0.1.
    check({0.1, 0.2},{-10.0, 10.0},0.01,
          {0.1, 0.2},
          { 0.1 - 2.0 * std::sqrt(0.001), 0.2 + 2.0 * std::sqrt(0.002)});

    // The interval contains alpha=e, so beta^- reaches its minimum -e.
    check({0.1, 0.2},{-10.0, 10.0},0.15,
          {0.1, 0.2},{-0.15,0.2 + 2.0 * std::sqrt(0.03)});

    // The interval lies below alpha=e, so beta^- is smallest at alpha=0.2.
    check({0.1, 0.2},{-10.0, 10.0},1.0,
          {0.1, 0.2},
          { 0.2 - 2.0 * std::sqrt(0.2), 0.2 + 2.0 * std::sqrt(0.2)});

    check({0.1, 0.2},{-10.0, 10.0},10.0,
          {0.1, 0.2},
          { 0.2 - 2.0 * std::sqrt(2.0), 0.2 + 2.0 * std::sqrt(2.0)});

    //Extra:
    check( {0.0,1.0}, {-1.0, 1.0 }, 1.0, {0.0,1.0}, {-1.0, 1.0 } );
    check( {9.8438128337251046e-10, 66.734366117519073},
           {-14.885516960320452, 14.208609519508997},
           193.40870184199235,
           {9.8438128337251046e-10, 66.734366117519073},
           {-14.885516960320452, 14.208609519508997} );
    std::cout<<"  Finished "<<nchecks<<" test cases"<<std::endl;
  }

  void test_spaceOutGrid()
  {
    using NC::VectD;
    using NC::Span;
    using NC::vectAt;

    auto too_close = [](double a, double b, double rtol) {
      nc_assert(std::isfinite(a));
      nc_assert(std::isfinite(b));
      nc_assert(std::isfinite(rtol));
      nc_assert(rtol >= 0.0 && rtol < 1.0);
      nc_assert(b > a);
      if (a == 0.0 || b == 0.0)
        return false;
      if ((a < 0.0) != (b < 0.0))
        return false;
      //Try to mimic FP arithmetic as it is in the spaceOutGrid implementation, to
      //avoid tiny FP issues.
      const double r = 1.0 + rtol;
      if (a > 0.0)
        return b < r * a;
      // For negative a < b, b is closer to zero.
      return a > r * b;
    };

    auto check = [&too_close](const Span<const double>& g, double rtol) {
      nc_assert(nc_is_grid(g));
      nc_assert(rtol >= 0.0 && rtol < 1.0);
      for (std::size_t i = 1; i < g.size(); ++i)
        REQUIRE(!too_close(vectAt(g, i - 1), vectAt(g, i), rtol));
    };
    auto callSpaceOutGrid = [&check](Span<double> g,double rtol)
    {
      NC::Optional<NC::PairDD> fb;
      if ( g.size() >= 2 ) {
        fb.emplace( g.front(), g.back() );
      }
      std::cout<<"Calling spaceOutGrid(";
      prtgrid(g);
      std::cout<<", rtol="<<NC::fmtg(rtol)<<")"<<std::endl;
      NC::VDOS::spaceOutGrid( g, rtol );
      std::cout<<"   -> result: ";
      prtgrid(g);
      std::cout<<std::endl;
      if ( fb.has_value() ) {
        REQUIRE( g.front() == fb.value().first );
        REQUIRE( g.back() == fb.value().second );
      }
      check(g,rtol);
    };
    auto callSpaceOutGridNoChange = [&callSpaceOutGrid](VectD g,
                                                        double rtol)
    {
      const VectD old = g;
      callSpaceOutGrid(g,rtol);
      REQUIRE(g == old);
    };

    callSpaceOutGridNoChange({1.0, 2.0, 4.0}, 0.0);
    callSpaceOutGridNoChange({1.0, 1.1, 1.21, 1.331},//exact rtol=0.1 spaced
                             0.1*(1.0-1e-14));
    callSpaceOutGridNoChange({-1.0, -0.8, 0.0, 0.8, 1.0}, 0.1);
    callSpaceOutGridNoChange({-1.0e-12, 0.0, 1.0e-12}, 0.99);
    callSpaceOutGridNoChange({-4.0, -2.0, -1.0}, 0.1);
    callSpaceOutGridNoChange({1.0, 2.0, 4.0}, 0.1);
    callSpaceOutGridNoChange({-1.0, 0.0, 1.0}, 0.1);
    callSpaceOutGridNoChange({-4.0, -2.0, -1.0, 0.0, 1.0, 2.0, 4.0}, 0.1);
    callSpaceOutGridNoChange({-4.0, -2.0, -1.0, 0.0, 1.0, 2.0, 4.0}, 0.1);

    // Equality at the threshold is considered sufficiently spaced.
    callSpaceOutGridNoChange({1.0, 1.1}, 0.1);
    callSpaceOutGridNoChange({-1.0, -0.9}, 0.1);
    // rtol == 0 is a no-op for a mixed-sign grid as well.
    callSpaceOutGridNoChange({-2.0, -1.0, 0.0, 1.0, 2.0}, 0.0);
    // A very small positive rtol can round 1.0 + rtol back to 1.0.
    callSpaceOutGridNoChange({-2.0, -1.0, 0.0, 1.0, 2.0},
                             std::numeric_limits<double>::denorm_min());

    {
      VectD g{1.0, 1.01, 1.0201, 1.1};
      callSpaceOutGrid(g, 0.02);
      REQUIRE(g[1] > 1.01);
      REQUIRE(g[2] > 1.0201);
    }

    {
      VectD g{-1.0, -0.99, -0.98, -0.8};
      callSpaceOutGrid(g, 0.02);
      REQUIRE(g[1] > -0.99);
      REQUIRE(g[2] > -0.98);
    }

    {
      VectD g{-1.0, -0.99, -0.9, -0.89999};
      callSpaceOutGrid(g, 0.005);
      REQUIRE(g[1] == -0.99);
      REQUIREFLTEQ(g[2],-0.90448994999999988);
    }

    {
      VectD g{1.0, 1.0001, 2.0};
      const double last = g.back();
      callSpaceOutGrid(g, 1.0e-3);
      REQUIRE(g.front() == 1.0);
      REQUIRE(g.back() == last);
      REQUIRE(g[1] > 1.0001);
    }


    // Zero at the beginning: only the positive suffix is processed.
    {
      VectD g{0.0, 1.0, 1.01, 2.0};
      callSpaceOutGrid(g, 0.1);
      REQUIRE(g.front() == 0.0);
      REQUIRE(g[1] == 1.0);
      REQUIRE(g[2] > 1.01);
      REQUIRE(g.back() == 2.0);
    }

    // Zero at the end: only the negative prefix is processed.
    {
      VectD g{-2.0, -1.01, -1.0, 0.0};
      callSpaceOutGrid(g, 0.1);
      REQUIRE(g.front() == -2.0);
      REQUIRE(g[1] < -1.01);
      REQUIRE(g[2] == -1.0);
      REQUIRE(g.back() == 0.0);
    }

    // Positive grid: successful backward pass after the forward pass
    // reaches the fixed last endpoint.
    {
      VectD g{1.0, 1.5, 1.51, 1.6};
      const double first = g.front();
      const double last = g.back();
      callSpaceOutGrid(g, 0.1);
      REQUIRE(g.front() == first);
      REQUIRE(g.back() == last);
      REQUIRE(g[1] < 1.5);
      REQUIRE(g[2] < 1.51);
    }

    // Negative grid: successful forward pass after the backward pass
    // reaches the fixed first endpoint.
    {
      VectD g{-1.0, -0.99, -0.8, -0.5};
      const double first = g.front();
      const double last = g.back();
      callSpaceOutGrid(g, 0.1);
      REQUIRE(g.front() == first);
      REQUIRE(g.back() == last);
      REQUIRE(g[1] > -0.99);
    }


    // Positive forward pass: move points to the right.
    {
      VectD g{1.0, 1.01, 1.0201, 1.1};
      callSpaceOutGrid(g, 0.02);
      REQUIRE(g[1] > 1.01);
      REQUIRE(g[2] > 1.0201);
    }

    // Positive backward pass: move points to the left.
    {
      VectD g{1.0, 1.5, 1.51, 1.6};
      callSpaceOutGrid(g, 0.1);
      REQUIRE(g.front() == 1.0);
      REQUIRE(g.back() == 1.6);
      REQUIRE(g[1] < 1.5);
      REQUIRE(g[2] < 1.51);
    }

    // Negative forward pass: move points toward zero.
    {
      VectD g{-1.0, -0.99, -0.8, -0.5};
      callSpaceOutGrid(g, 0.1);
      REQUIRE(g.front() == -1.0);
      REQUIRE(g.back() == -0.5);
      REQUIRE(g[1] > -0.99);
    }

    // Negative backward pass: move an interior point away from zero,
    {
      VectD g{-10.0, -2.0, -1.0, -0.99};
      callSpaceOutGrid(g, 0.1);
      REQUIREFLTEQ(g.at(1),-2.0);
      REQUIREFLTEQ(g.at(2),-1.089);
    }

    // Floating-point regression test for the negative forward pass.
    {
      VectD g{-1.6, -1.51, -1.5, -1.0};
      callSpaceOutGrid(g, 0.1);
      REQUIRE(g.front() == -1.6);
      REQUIRE(g.back() == -1.0);
    }

    // Zero at the beginning.
    {
      VectD g{0.0, 1.0, 1.01, 2.0};
      callSpaceOutGrid(g, 0.1);
      REQUIRE(g.front() == 0.0);
      REQUIRE(g[1] == 1.0);
      REQUIRE(g[2] > 1.01);
      REQUIRE(g.back() == 2.0);
    }

    // Zero at the end.
    {
      VectD g{-2.0, -1.01, -1.0, 0.0};
      callSpaceOutGrid(g, 0.1);
      REQUIRE(g.front() == -2.0);
      REQUIRE(g[1] < -1.01);
      REQUIRE(g[2] == -1.0);
      REQUIRE(g.back() == 0.0);
    }

    {
      VectD g{-4.0, -4.0+1e-12, -1.000000001e-12, -1e-12, 0.0,
              1e-10, 1.0000005e-10, 17.0, 17.00000001};
      callSpaceOutGrid(g, 0.0001);
    }

    //Test exceptions, both always on and those from dbg-build only asserts:
    auto requireThrow = [](VectD g, double rtol)
    {
      bool thrown = false;
      bool thrown_invalidmsg = false;
      try {
        NC::VDOS::spaceOutGrid(g, rtol);
      } catch (const NC::Error::BadInput& e) {
        thrown = true;
        if (NC::StrView(e.what()?e.what():"")!="Unable to space out grid")
          thrown_invalidmsg = true;
      }
      if (!thrown) {
        std::cout<<"ERROR: Did not throw expected BadInput"<<std::endl;
      } else if (thrown_invalidmsg) {
        std::cout<<"ERROR: Threw BadInput as expected but with wrong message."
                 <<std::endl;
      } else {
        std::cout<<"  -> Emitted expected BadInput"<<std::endl;
      }
      REQUIRE(thrown&&!thrown_invalidmsg);
    };

    auto requireAssert = [](VectD g, double rtol)
    {
#ifdef NDEBUG
      (void)g;
      (void)rtol;
#else
      //nc_assert raise NC::Error::LogicError in dbg builds.
      bool thrown = false;
      try {
        NC::VDOS::spaceOutGrid(g, rtol);
      } catch (const NC::Error::LogicError&) {
        thrown = true;
      }
      if (!thrown)
        std::cout<<"ERROR: Did not trigger assert as expected"<<std::endl;
      REQUIRE(thrown);
#endif
    };

    requireThrow({1.0, 1.01, 1.1, 1.3},0.1);
    requireThrow({-1.0, -0.99, -0.9, -0.8},0.1);
    requireThrow({1.0, 1.01, 1.02},0.02);
    requireThrow({-1.0, -0.99, -0.98},0.02);
    requireThrow({-1.0, -0.99, -0.9, -0.8},0.1);

    const double dmax = std::numeric_limits<double>::max();
    // Positive forward pass: r * a overflows.
    requireThrow({dmax / 1.0001, dmax}, 1.0e-3);
    // Negative backward pass: r * b overflows in magnitude.
    requireThrow({-dmax, -dmax / 1.0001}, 1.0e-3);

    requireAssert({},0.1);
    requireAssert({1.0},0.1);
    requireAssert({1.0,2.0},-0.1);
    requireAssert({1.0,2.0},1.0);
    requireAssert({1.0,2.0},NC::kInfinity);
    requireAssert({1.0, 1.0, 2.0},0.1);
    requireAssert({1.0, 2.0, 1.5},0.1);

    requireAssert({std::numeric_limits<double>::quiet_NaN(), 1.0}, 0.1);
    requireAssert({1.0, std::numeric_limits<double>::quiet_NaN()}, 0.1);

    requireAssert({-std::numeric_limits<double>::infinity(), 1.0}, 0.1);
    requireAssert({1.0, std::numeric_limits<double>::infinity()}, 0.1);
    requireAssert({1.0, -std::numeric_limits<double>::infinity()}, 0.1);

    requireAssert({1.0, 2.0}, std::numeric_limits<double>::quiet_NaN());
    // Invalid input is still diagnosed when rtol is zero.
    requireAssert({1.0, 1.0}, 0.0);
    requireAssert({2.0, 1.0}, 0.0);
    requireAssert({std::numeric_limits<double>::quiet_NaN(), 1.0}, 0.0);


    const double nan = std::numeric_limits<double>::quiet_NaN();
    const double inf = std::numeric_limits<double>::infinity();

    requireAssert({nan, 1.0}, 0.1);
    requireAssert({1.0, nan}, 0.1);

    requireAssert({inf, 2.0}, 0.1);
    requireAssert({1.0, inf}, 0.1);

    requireAssert({-inf, 1.0}, 0.1);
    requireAssert({1.0, -inf}, 0.1);

    requireAssert({1.0, 2.0}, nan);

    requireAssert({1.0, 2.0}, -std::numeric_limits<double>::denorm_min());
    requireAssert({1.0, 2.0}, 1.0);
  }

  void testTopOffGrid()
  {
    using NC::VectD;
    using NC::Optional;

    auto tog = []( VectD g, std::size_t npts, Optional<double> rtol,
                   VectD gexpected )
    {
      REQUIRE(NC::nc_is_grid(g));
      REQUIRE(NC::nc_is_grid(gexpected));
      std::cout<<"Test topOffGrid(";
      prtgrid(g);
      std::cout<<", npts="<<npts;
      if ( rtol.has_value() )
        std::cout<<", rtol="<<NC::fmtg(rtol.value());
      else
        std::cout<<", rtol=<default>";
      std::cout<<")"<<std::endl;
      if ( rtol.has_value() )
        NC::VDOS::topOffGrid(g, npts, rtol.value() );
      else
        NC::VDOS::topOffGrid(g, npts);
      std::cout<<"   ->   result: ";
      prtgrid(g);
      std::cout<<std::endl;
      bool ok = ( gexpected.size() == g.size() );
      if (ok) {
        for ( auto i : NC::ncrange(g.size()) ) {
          if (!NC::floateq(g.at(i),gexpected.at(i),1e-13,1e-16))
            ok=false;
        }
      }
      if (!ok) {
        std::cout<<"   -> expected: ";
        prtgrid(gexpected);
        std::cout<<std::endl;
        std::cout<<"ERROR: Mismatch!!"<<std::endl;
        REQUIRE(ok);
      }
      REQUIRE(NC::nc_is_grid(g));
    };

    const auto DEF_RTOL = NC::NullOpt;

    tog({-4.0, -2.0, 0.0, 2.0, 4.0},9,DEF_RTOL,
        {-4.0, -3.0, -2.0, -1.0, 0.0,1.0, 2.0, 3.0, 4.0});

    // Positive-side intervals win ties before sorting.
    tog({-4.0, -2.0, 0.0, 2.0, 4.0}, 7, DEF_RTOL,
        {-4.0, -2.0, -1.0, 0.0,1.0, 2.0, 4.0});

    // Intervals crossing zero are ignored.
    tog({-2.0, -1.0, 1.0, 2.0},6, 0.1,
        {-2.0, -1.5, -1.0, 1.0, 1.5, 2.0});

    // Zero-ended intervals qualify regardless of rtol.
    tog({-2.0, -1.0, 0.0, 1.0, 2.0},7, 1.0,
        {-2.0, -1.0, -0.5, 0.0,0.5, 1.0, 2.0});

    // A ratio equal to 1 + rtol does not qualify.
    tog({0.0, 1.0, 2.0, 4.0},5, 1.0,
        {0.0, 0.5, 1.0, 2.0, 4.0});

    // A ratio greater than 1 + rtol qualifies.
    tog({0.0, 1.0, 2.0, 4.0}, 7, 0.999,
        {0.0, 0.5, 1.0, 1.5, 2.0, 3.0, 4.0});

    //can't insert more even if allowed:
    tog({0.0, 1.0, 2.0, 4.0}, 9, 0.999,
        {0.0, 0.5, 1.0, 1.5, 2.0, 3.0, 4.0});

    //and limited by one less pt:
    tog({0.0, 1.0, 2.0, 4.0}, 6, 0.999,
        {0.0, 0.5, 1.0, 1.5, 2.0, 4.0});

    // Closely spaced nonzero endpoints are rejected.
    tog({0.0, 1.0, 1.5, 1.75}, 6, 1.0,
        {0.0, 0.5, 1.0, 1.5, 1.75});

    // Positive-only grids work.
    tog({0.0, 1.0, 2.0, 4.0}, 7, 0.1,
        {0.0, 0.5, 1.0, 1.5,2.0, 3.0, 4.0});

    // Negative-only grids work.
    tog({-4.0, -2.0, -1.0}, 5, 0.1,
        {-4.0, -3.0, -2.0, -1.5, -1.0});

    {
      // The function may be called again to fill remaining intervals.
      const VectD g{-4.0, -2.0, 0.0, 2.0, 4.0};
      const VectD gintermediate{-4.0, -2.0, -1.0, 0.0, 1.0, 2.0, 4.0};
      tog(g, 7, DEF_RTOL, gintermediate);
      const VectD gfinal9{-4.0, -2.0, -1.0, -0.5, 0.0, 0.5, 1.0, 2.0, 4.0};
      const VectD gfinal8{-4.0, -2.0, -1.0, 0.0, 0.5, 1.0, 2.0, 4.0};
      tog(gintermediate, 8, DEF_RTOL, gfinal8);
      tog(gintermediate, 9, DEF_RTOL, gfinal9);
    }

    // npts limits insertion even when more suitable intervals remain.
    tog({-8.0, -4.0, 0.0, 4.0, 8.0}, 6, DEF_RTOL,
        {-8.0, -4.0, 0.0, 2.0, 4.0, 8.0});


    // Entirely negative, with both intervals qualifying.
    tog({-8.0, -4.0, -1.0}, 5, 0.1,
        {-8.0, -6.0, -4.0, -2.5, -1.0});

    // Entirely negative, with one interval rejected.
    tog({-8.0, -7.0, -1.0}, 4, 0.1,
        {-8.0, -7.0, -4.0, -1.0});

    // Negative values ending at zero.
    tog({-8.0, -4.0, 0.0}, 5, 0.1,
        {-8.0, -6.0, -4.0, -2.0, 0.0});

    // Negative values ending at zero, with a large rtol.
    tog({-8.0, -4.0, 0.0}, 5, 100.0,
        {-8.0, -4.0, -2.0, 0.0});

    // Zero followed by positive values, with a large rtol.
    tog({0.0, 4.0, 8.0}, 5, 100.0,
        {0.0, 2.0, 4.0, 8.0});

    // Positive-side intervals win equal nearness ties.
    tog({-4.0, -2.0, 0.0, 2.0, 4.0}, 5, 0.1,
        {-4.0, -2.0, 0.0, 2.0, 4.0});
    tog({-4.0, -2.0, 0.0, 2.0, 4.0}, 6, 0.1,
        {-4.0, -2.0, 0.0, 1.0, 2.0, 4.0});
    tog({-4.0, -2.0, 0.0, 2.0, 4.0}, 7, 0.1,
        {-4.0, -2.0, -1.0, 0.0, 1.0, 2.0, 4.0});
    tog({-4.0, -2.0, 0.0, 2.0, 4.0}, 8, 0.1,
        {-4.0, -2.0, -1.0, 0.0, 1.0, 2.0, 3.0, 4.0});
    tog({-4.0, -2.0, 0.0, 2.0, 4.0}, 9, 0.1,
        {-4.0, -3.0, -2.0, -1.0, 0.0, 1.0, 2.0, 3.0, 4.0});
    tog({-4.0, -2.0, 0.0, 2.0, 4.0}, 200, 0.1,
        {-4.0, -3.0, -2.0, -1.0, 0.0, 1.0, 2.0, 3.0, 4.0});

    // A second call operates on the newly created grid intervals.
    {
      const VectD g{0.0, 1.0, 2.0};
      const VectD g1{0.0, 0.5, 1.0, 2.0};
      const VectD g2{0.0, 0.25, 0.5, 1.0, 2.0};
      tog(g, 4, 0.1, g1);
      tog(g1, 5, 0.1, g2);
    }

    // Zero followed by positive values.
    tog({0.0, 4.0, 8.0}, 5, 0.1,
        {0.0, 2.0, 4.0, 6.0, 8.0});

    // Entirely positive, without a zero endpoint.
    tog({1.0, 4.0, 8.0}, 5, 0.1,
        {1.0, 2.5, 4.0, 6.0, 8.0});

    // Entirely positive, with one interval rejected.
    tog({1.0, 1.05, 4.0}, 4, 0.1,
        {1.0, 1.05, 2.525, 4.0});

    // An interval crossing zero is ignored.
    tog({-10.0, 10.0}, 3, 0.1,
        {-10.0, 10.0});

    // Crossing-zero interval plus qualifying one-sided intervals.
    tog({-10.0, -1.0, 1.0, 10.0}, 6, 0.1,
        {-10.0, -5.5, -1.0, 1.0, 5.5, 10.0});

    // The ratio comparison is strict: equality does not qualify.
    tog({1.0, 2.0, 4.0}, 4, 1.0,
        {1.0, 2.0, 4.0});

    // A ratio just greater than 1 + rtol qualifies.
    tog({1.0, 2.0, 4.001}, 5, 1.0,
        {1.0, 2.0, 3.0005, 4.001});

    // A ratio just below 1 + rtol does not qualify.
    tog({1.0, 2.0, 3.999}, 4, 1.0,
        {1.0, 2.0, 3.999});

    // Only one interval can be used during a call.
    tog({0.0, 1.0, 2.0}, 4, 0.1,
        {0.0, 0.5, 1.0, 2.0});

    // Very different positive scales.
    tog({1.0e-300, 1.0e-150, 1.0e150, 1.0e300}, 7, 0.1,
        {1.0e-300, 5.0e-151, 1.0e-150,
         5.0e149, 1.0e150, 5.0e299, 1.0e300});

    // Very different negative scales.
    tog({-1.0e300, -1.0e150, -1.0e-150, -1.0e-300}, 7, 0.1,
        {-1.0e300, -5.0e299, -1.0e150,
         -5.0e149, -1.0e-150, -5.0e-151, -1.0e-300});

    // Very different scales on both sides of zero.
    tog({-1.0e300, -1.0e150, 0.0, 1.0e150, 1.0e300},
        9, 0.1,
        {-1.0e300, -5.0e299, -1.0e150, -5.0e149,
         0.0, 5.0e149, 1.0e150, 5.0e299, 1.0e300});

    // A huge rtol must not cause an insertion.
    tog({1.0, 2.0, 4.0}, 4, 1.0e308,
        {1.0, 2.0, 4.0});

    // Small finite values.
    tog({1.0e-300, 2.0e-300, 4.0e-300}, 5, 0.1,
        {1.0e-300, 1.5e-300, 2.0e-300,
         3.0e-300, 4.0e-300});

    // Subnormal values remain finite and ordered.
    tog({1.0e-320, 2.0e-320, 4.0e-320}, 5, 0.1,
        {1.0e-320, 1.5e-320, 2.0e-320,
         3.0e-320, 4.0e-320});

    // An already-full grid is unchanged.
    tog({-4.0, -2.0, 0.0, 2.0, 4.0}, 5, DEF_RTOL,
        {-4.0, -2.0, 0.0, 2.0, 4.0});

    // A grid larger than requested is also unchanged.
    tog({-4.0, -2.0, 0.0, 2.0, 4.0}, 3, 0.1,
        {-4.0, -2.0, 0.0, 2.0, 4.0});

    // The early return applies to negative-only grids.
    tog({-8.0, -4.0, -1.0}, 3, 0.1,
        {-8.0, -4.0, -1.0});

    // The early return applies to positive-only grids, even when
    // suitable intervals are available.
    tog({0.0, 1.0, 2.0, 4.0}, 4, 100.0,
        {0.0, 1.0, 2.0, 4.0});

    // No modification occurs when npts is one below the current size.
    tog({0.0, 1.0, 2.0, 4.0}, 3, 0.1,
        {0.0, 1.0, 2.0, 4.0});
  }

  void testMakeCommonGrid()
  {
    using NC::VDOS::makeCommonGrid;
    using NC::VectD;
    using NC::vectAt;
    using NC::Span;
    using G = NC::VDOS::EquidistantGrid;

    REQUIRE( makeCommonGrid( Span<const G>() ).empty() );

    const std::vector<G> one{{2.0, 0.5, 3}};
    const VectD a = makeCommonGrid(one);

    REQUIRE( a.size() == 3 );
    REQUIREFLTEQ(vectAt(a, 0), 2.0);
    REQUIREFLTEQ(vectAt(a, 1), 2.5);
    REQUIREFLTEQ(vectAt(a, 2), 3.0);

    const std::vector<G> merged{
      {0.0, 1.0, 4},
      {0.05, 1.0, 3}
    };
    const VectD b = makeCommonGrid(merged);

    REQUIRE( b.size() == 4 );
    REQUIREFLTEQ(vectAt(b, 0), 0.0);
    REQUIREFLTEQ(vectAt(b, 1), 1.0);
    REQUIREFLTEQ(vectAt(b, 2), 2.0);
    REQUIREFLTEQ(vectAt(b, 3), 3.0);

    const std::vector<G> distinct{
      {0.0, 1.0, 3},
      {0.3, 1.0, 2}
    };
    const VectD c = makeCommonGrid(distinct);

    REQUIRE( c.size() == 5 );
    REQUIREFLTEQ(vectAt(c, 0), 0.0);
    REQUIREFLTEQ(vectAt(c, 1), 0.3);
    REQUIREFLTEQ(vectAt(c, 2), 1.0);
    REQUIREFLTEQ(vectAt(c, 3), 1.3);
    REQUIREFLTEQ(vectAt(c, 4), 2.0);

    {
      const std::vector<G> grids{
        {0.0, 1.0, 3},
        {0.3, 1.0, 3},
        {0.6, 1.0, 3}
      };
      const VectD pts = makeCommonGrid(grids);
      const VectD expected{
        0.0, 0.3, 0.6,
        1.0, 1.3, 1.6,
        2.0, 2.3, 2.6
      };

      REQUIRE( pts.size() == expected.size() );
      for ( std::size_t i = 0; i < expected.size(); ++i )
        REQUIREFLTEQ(vectAt(pts, i), vectAt(expected, i));
    }
  }

  void testCoverEquidistantGrids()
  {
    using EG = NC::VDOS::EquidistantGrid;
    using NC::VDOS::coverEquidistantGrids;
    using NC::ncmax;

    {
      const EG a{0.0, 1.0, 3};
      const EG b{1.5, 1.0, 2};
      const auto g = coverEquidistantGrids(a, b);
      REQUIRE(g.x0 == 0.0);
      REQUIRE(g.binWidth == 1.0);
      REQUIRE(g.npts == 4);
      REQUIRE(g.x1() == 3.0);
    }

    {
      const EG a{2.0, 0.5, 3};
      const EG b{0.0, 0.5, 5};
      const auto g = coverEquidistantGrids(a, b);

      REQUIRE(g.x0 == 0.0);
      REQUIRE(g.binWidth == 0.5);
      REQUIRE(g.npts == 7);
      REQUIRE(g.x1() == 3.0);
    }


    {
      const EG a{0.0, 0.2, 3};
      const EG b{0.31, 0.2, 2};
      const auto g = coverEquidistantGrids(a, b);

      REQUIRE(g.x0 == 0.0);
      REQUIRE(g.binWidth == 0.2);
      REQUIRE(g.npts == 4);
      REQUIRE(g.x1() >= ncmax(a.x1(), b.x1()));

      REQUIREFLTEQ(
                   g.x1() - ncmax(a.x1(), b.x1()),
                   0.09);
    }

    {
      const EG a{10.0, 0.25, 5};
      const EG b{10.0, 0.25, 3};
      const auto g = coverEquidistantGrids(a, b);

      REQUIRE(g.x0 == 10.0);
      REQUIRE(g.binWidth == 0.25);
      REQUIRE(g.npts == 5);
      REQUIRE(g.x1() == a.x1());
    }

    {
      const EG a{1.0e9, 0.25, 5};
      const EG b{1.0e9 + 0.5, 0.25, 5};
      const auto g = coverEquidistantGrids(a, b);

      REQUIRE(g.x0 == a.x0);
      REQUIRE(g.binWidth == 0.25);
      REQUIRE(g.npts == 7);
      REQUIRE(g.x1() >= ncmax(a.x1(), b.x1()));

      REQUIREFLTEQ(
                   g.x1() - ncmax(a.x1(), b.x1()),
                   0.0);
    }


    {
      const EG a{-1.0e9, 0.5, 5};
      const EG b{-1.0e9 + 1.5, 0.5, 5};
      const auto g = coverEquidistantGrids(a, b);

      REQUIRE(g.x0 == a.x0);
      REQUIRE(g.binWidth == 0.5);
      REQUIRE(g.npts == 8);
      REQUIRE(g.x1() >= ncmax(a.x1(), b.x1()));

      REQUIREFLTEQ(
                   g.x1() - ncmax(a.x1(), b.x1()),
                   0.0);
    }
  }
}

namespace {
  void testCapGridRatio()
  {
    using NC::VectD;
    auto t = []( VectD g, double rmax, bool expect_unchanged )
    {
      std::cout<<"Test capGridRatio(";
      prtgrid(g);
      std::cout<<", rmax="<<NC::fmtg(rmax)<<")"<<std::endl;
      const VectD orig = g;
      NC::VDOS::capGridRatio( g, rmax );
      std::cout<<"   ->   result: ";
      prtgrid(g,"%.14g");
      std::cout<<std::endl;
      REQUIRE( g.size() == orig.size() );
      REQUIRE( NC::nc_is_grid(g) );
      REQUIRE( g.at(0) == orig.at(0) );
      REQUIRE( g.at(1) == orig.at(1) );
      REQUIRE( g.back() == orig.back() );
      for ( auto i : NC::ncrange( std::size_t(2), g.size() ) )
        REQUIRE( g.at(i) / g.at(i-1) <= rmax * ( 1.0 + 1e-12 ) );
      if ( expect_unchanged )
        REQUIRE( g == orig );
    };
    //No coarse intervals:
    t( { 0.0, 1.0, 1.5, 2.0, 2.5, 3.0 }, 2.0, true );
    //The first interval is never capped:
    t( { 0.0, 1e-5, 1.5e-5, 2e-5, 3e-5 }, 2.0, true );
    //One coarse interval, with near-duplicate points to remove:
    t( { 0.0, 1.0, 1.001, 1.5, 2.0, 2.002, 3.0, 24.0, 30.0, 35.0, 40.0,
         45.0, 50.0 }, 2.0, false );
    //Several coarse intervals:
    t( { 0.0, 0.1, 0.11, 0.12, 0.13, 0.14, 0.15, 0.16, 0.17, 0.18, 0.19,
         0.2, 1.0, 1.1, 1.2, 1.3, 1.4, 1.5, 1.6, 1.7, 1.8, 1.9, 2.0, 10.0 },
       1.5, false );
    //Ratios exactly at rmax (lattice points) are not coarse, also not after
    //perturbations at the rounding error level:
    t( { 0.0, 1.0, 2.0, 4.0, 8.0, 16.0 }, 2.0, true );
    t( { 0.0, 1.0, 2.0*(1+1e-14), 4.0*(1-1e-14), 8.0, 16.0*(1+1e-14) }, 2.0,
       true );
    //First point not zero:
    t( { 0.5, 1.0, 1.01, 1.02, 1.03, 1.04, 1.05, 4.0 }, 1.5, false );
  }
}

namespace {
  void testCreateConfig()
  {
    for ( int raw : { 0, 1, 2, 3, 4, 5, 6, 100, 106, 1000, 1005 } ) {
      const auto cfg = NC::VDOS::createConfig( NC::VDOS::VDOSLux( raw ) );
      std::cout << "  vdoslux=" << raw << " range_accuracy="
                << NC::fmt( cfg.range_accuracy ) << " relcontriblvl="
                << NC::fmt( cfg.relcontriblvl ) << " max_gn_npts="
                << cfg.max_gn_npts << " grid=" << cfg.grid_nalpha << "x"
                << cfg.grid_nbeta << " rmax="
                << NC::fmt( cfg.grid_max_alpha_ratio ) << " fill_cut_factor="
                << NC::fmt( cfg.fill_cut_factor ) << "/"
                << NC::fmt( cfg.fill_cut_factor_g12 )
                << " aniso_npoints_triaxial=";
      if ( cfg.aniso_npoints_triaxial.has_value() )
        std::cout << cfg.aniso_npoints_triaxial.value();
      else
        std::cout << "unset";
      if ( cfg.aniso_triaxial_lvl.has_value() )
        std::cout << " aniso_triaxial_lvl=" << cfg.aniso_triaxial_lvl.value();
      std::cout << std::endl;
    }
  }
}

int main() {
  std::cout<<"Testing createConfig"<<std::endl;
  testCreateConfig();
  std::cout<<"Testing findABExtentWithinKB"<<std::endl;
  testfindABExtentWithinKB();
  testFindABExtentVaryingTopology();
  std::cout<<"Testing findABExtentWithinKB... done"<<std::endl;
  std::cout<<"Testing spaceOutGrid"<<std::endl;
  test_spaceOutGrid();
  std::cout<<"Testing spaceOutGrid... done"<<std::endl;
  std::cout<<"Testing topOffGrid"<<std::endl;
  testTopOffGrid();
  std::cout<<"Testing topOffGrid... done"<<std::endl;
  std::cout<<"Testing capGridRatio"<<std::endl;
  testCapGridRatio();
  std::cout<<"Testing capGridRatio... done"<<std::endl;
  std::cout<<"Testing makeCommonGrid"<<std::endl;
  testMakeCommonGrid();
  std::cout<<"Testing makeCommonGrid... done"<<std::endl;
  std::cout<<"Testing coverEquidistantGrids"<<std::endl;
  testCoverEquidistantGrids();
  std::cout<<"Testing coverEquidistantGrids... done"<<std::endl;
  return 0.0;
}
