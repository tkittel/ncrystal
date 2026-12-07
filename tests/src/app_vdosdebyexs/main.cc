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

#include "NCrystal/internal/vdos/NCVDOSDebyeXS.hh"
#include "NCrystal/internal/vdos/NCVDOSAniso.hh"
#include "NCrystal/internal/utils/NCMath.hh"
#include "NCrystal/internal/utils/NCIsoXSUtils.hh"
#include "TestLibFpe/FPE.hh"
#include <iostream>

//Tests VDOSDebyeXS against the exact Debye model (values from the reference
//in devel/simplebuild/static/NCDev/scripts/fit_vdosdebye_xs), for kernels
//spanning the supported range incl. x=theta/T beyond the fit range (2000),
//and energies u=E/(k theta) from 1e-4 to beyond the fit range (5000).

namespace NC = NCrystal;

#define REQUIRE(x) nc_assert_always(x)

namespace {
  struct Ref { double tdebye, temp, mass, u, sigma1, sigmamp; };
  const Ref refs[] = {
      { 3.0, 100.0, 1.00794, 0.0001, 0.023468446657, 162.787930839 },
      { 3.0, 100.0, 1.00794, 0.3, 0.00042847341495, 2.98097186776 },
      { 3.0, 100.0, 1.00794, 1.0, 0.000234684759897, 1.64407997999 },
      { 3.0, 100.0, 1.00794, 2.2, 0.000158224668792, 1.12146848535 },
      { 3.0, 100.0, 1.00794, 2.9, 0.000137811916213, 0.983369855982 },
      { 3.0, 100.0, 1.00794, 3.1, 0.000133292234913, 0.952934071701 },
      { 3.0, 100.0, 1.00794, 4.3, 0.000113172889219, 0.818320833145 },
      { 3.0, 100.0, 1.00794, 30.0, 3.60213716491e-05, 0.379200939882 },
      { 3.0, 100.0, 1.00794, 700.0, 1.78350490586e-06, 0.255769373351 },
      { 3.0, 100.0, 1.00794, 5000.0, 2.49811592484e-07, 0.250653166652 },
      { 50.0, 100.0, 12.011, 0.0001, 8.44747139965, 8.31411246991 },
      { 50.0, 100.0, 12.011, 0.3, 0.236158913722, 0.328555920881 },
      { 50.0, 100.0, 12.011, 1.0, 0.201508915674, 0.480847142817 },
      { 50.0, 100.0, 12.011, 2.2, 0.111525239436, 0.660097230999 },
      { 50.0, 100.0, 12.011, 2.9, 0.0848678945067, 0.705989001717 },
      { 50.0, 100.0, 12.011, 3.1, 0.0794097017079, 0.715342376723 },
      { 50.0, 100.0, 12.011, 4.3, 0.0572749560304, 0.753252999552 },
      { 50.0, 100.0, 12.011, 30.0, 0.00821237114014, 0.837047549329 },
      { 50.0, 100.0, 12.011, 700.0, 0.000351961301258, 0.850456732128 },
      { 50.0, 100.0, 12.011, 5000.0, 4.92745828157e-05, 0.850973081217 },
      { 130.0, 100.0, 26.9815, 0.0001, 1.87200806742, 0.204813866449 },
      { 130.0, 100.0, 26.9815, 0.3, 0.0892063134881, 0.0136150437497 },
      { 130.0, 100.0, 26.9815, 1.0, 0.184235676716, 0.0458562459638 },
      { 130.0, 100.0, 26.9815, 2.2, 0.278077105413, 0.156676678341 },
      { 130.0, 100.0, 26.9815, 2.9, 0.284079391442, 0.231358537631 },
      { 130.0, 100.0, 26.9815, 3.1, 0.282535831371, 0.252201691637 },
      { 130.0, 100.0, 26.9815, 4.3, 0.258565188157, 0.366366299866 },
      { 130.0, 100.0, 26.9815, 30.0, 0.046166435845, 0.837373768784 },
      { 130.0, 100.0, 26.9815, 700.0, 0.00197856203122, 0.925289042667 },
      { 130.0, 100.0, 26.9815, 5000.0, 0.00027699868449, 0.92867781925 },
      { 330.0, 100.0, 55.845, 0.0001, 0.174652373769, 0.00204463825385 },
      { 330.0, 100.0, 55.845, 0.3, 0.0117805062672, 0.000209486441277 },
      { 330.0, 100.0, 55.845, 1.0, 0.0458629956128, 0.00139448717802 },
      { 330.0, 100.0, 55.845, 2.2, 0.119951395003, 0.0101364131683 },
      { 330.0, 100.0, 55.845, 2.9, 0.15460491612, 0.0193928853879 },
      { 330.0, 100.0, 55.845, 3.1, 0.163482949844, 0.0224945575573 },
      { 330.0, 100.0, 55.845, 4.3, 0.208290530447, 0.0445917368313 },
      { 330.0, 100.0, 55.845, 30.0, 0.190945032309, 0.576241182489 },
      { 330.0, 100.0, 55.845, 700.0, 0.00853232058729, 0.947772829442 },
      { 330.0, 100.0, 55.845, 5000.0, 0.00119452488225, 0.962443639529 },
      { 1100.0, 100.0, 1.00794, 0.0001, 0.164502870864, 0.005115430279 },
      { 1100.0, 100.0, 1.00794, 0.3, 0.0279983791982, 0.00155713918525 },
      { 1100.0, 100.0, 1.00794, 1.0, 0.123309043476, 0.0263726301708 },
      { 1100.0, 100.0, 1.00794, 2.2, 0.0712673473664, 0.128702341384 },
      { 1100.0, 100.0, 1.00794, 2.9, 0.0542611876231, 0.157606129346 },
      { 1100.0, 100.0, 1.00794, 3.1, 0.0507878523325, 0.163303627005 },
      { 1100.0, 100.0, 1.00794, 4.3, 0.0366764759857, 0.187295506094 },
      { 1100.0, 100.0, 1.00794, 30.0, 0.00526513413615, 0.240857548762 },
      { 1100.0, 100.0, 1.00794, 700.0, 0.0002256549435, 0.249436186401 },
      { 1100.0, 100.0, 1.00794, 5000.0, 3.15916936571e-05, 0.249766520268 },
      { 4000.0, 100.0, 207.2, 0.0001, 1.35666217981e-05, 5.3490983145e-11 },
      { 4000.0, 100.0, 207.2, 0.3, 0.000167570863412, 5.63699891772e-09 },
      { 4000.0, 100.0, 207.2, 1.0, 0.00554688554438, 3.8993039783e-06 },
      { 4000.0, 100.0, 207.2, 2.2, 0.0221133115686, 0.000204778126827 },
      { 4000.0, 100.0, 207.2, 2.9, 0.0314866468048, 0.000503282325093 },
      { 4000.0, 100.0, 207.2, 3.1, 0.0341246667571, 0.000611974469991 },
      { 4000.0, 100.0, 207.2, 4.3, 0.0495547414806, 0.00147654042166 },
      { 4000.0, 100.0, 207.2, 30.0, 0.246169227169, 0.0791352325604 },
      { 4000.0, 100.0, 207.2, 700.0, 0.0487092263527, 0.892917316422 },
      { 4000.0, 100.0, 207.2, 5000.0, 0.00681929186917, 0.976696083729 },
      { 95000.0, 100.0, 15.999, 0.0001, 2.99551957093e-09, 4.53122830746e-18 },
      { 95000.0, 100.0, 15.999, 0.3, 0.00184587877718, 4.22887814239e-07 },
      { 95000.0, 100.0, 15.999, 1.0, 0.0605518642891, 0.000515042252572 },
      { 95000.0, 100.0, 15.999, 2.2, 0.187155015924, 0.0236176430083 },
      { 95000.0, 100.0, 15.999, 2.9, 0.22952026745, 0.0517286170059 },
      { 95000.0, 100.0, 15.999, 3.1, 0.238529050945, 0.0609258636343 },
      { 95000.0, 100.0, 15.999, 4.3, 0.271240192984, 0.122169928098 },
      { 95000.0, 100.0, 15.999, 30.0, 0.0881047095479, 0.709030111251 },
      { 95000.0, 100.0, 15.999, 700.0, 0.00377653458672, 0.877366152504 },
      { 95000.0, 100.0, 15.999, 5000.0, 0.000528714842239, 0.883849047754 },
      { 200000.0, 100.0, 1.00794, 0.0001, 3.95085205973e-09, -1.35595223338e-15 },
      { 200000.0, 100.0, 1.00794, 0.3, 0.0141266748409, 5.10226782945e-05 },
      { 200000.0, 100.0, 1.00794, 1.0, 0.126257323674, 0.0151511630148 },
      { 200000.0, 100.0, 1.00794, 2.2, 0.0751602458695, 0.120797348337 },
      { 200000.0, 100.0, 1.00794, 2.9, 0.0572217300098, 0.151636814692 },
      { 200000.0, 100.0, 1.00794, 3.1, 0.0535576356583, 0.157696486194 },
      { 200000.0, 100.0, 1.00794, 4.3, 0.0386736034302, 0.183263671037 },
      { 200000.0, 100.0, 1.00794, 30.0, 0.00555140562741, 0.240279486502 },
      { 200000.0, 100.0, 1.00794, 700.0, 0.000237923718966, 0.249411412293 },
      { 200000.0, 100.0, 1.00794, 5000.0, 3.3309322221e-05, 0.249763051893 },
  };
  //Unphysical T/TDebye in [50,1000] (x=TDebye/T in [0.001,0.02], fitted to
  //1e-2), incl. energies beyond the fit range (umax=1000*0.015/x):
  const Ref refs_crude[] = {
      { 0.33, 300.0, 1.00794, 0.0001, 0.000164816185303, 850.242134222 },
      { 0.33, 300.0, 1.00794, 0.3, 3.00911808516e-06, 15.5249322167 },
      { 0.33, 300.0, 1.00794, 1.0, 1.64816185352e-06, 8.50553597158 },
      { 0.33, 300.0, 1.00794, 3.0, 9.51566689942e-07, 4.91426913936 },
      { 0.33, 300.0, 1.00794, 30.0, 3.00911809081e-07, 1.56932981422 },
      { 0.33, 300.0, 1.00794, 1000.0, 4.11338097585e-08, 0.358029119697 },
      { 0.33, 300.0, 1.00794, 20000.0, 2.28898744717e-09, 0.255502108757 },
      { 0.33, 300.0, 1.00794, 100000.0, 4.57995445302e-10, 0.250956658189 },
      { 0.33, 300.0, 15.999, 0.0001, 0.0104228255186, 755.923140291 },
      { 0.33, 300.0, 15.999, 0.3, 0.000190293888549, 13.8252586767 },
      { 0.33, 300.0, 15.999, 1.0, 0.000104228255385, 7.60310740912 },
      { 0.33, 300.0, 15.999, 3.0, 6.01762114208e-05, 4.44006577411 },
      { 0.33, 300.0, 15.999, 30.0, 1.80215886172e-05, 1.60918467428 },
      { 0.33, 300.0, 15.999, 1000.0, 7.26472319386e-07, 0.910261566722 },
      { 0.33, 300.0, 15.999, 20000.0, 3.63493421607e-08, 0.886172143442 },
      { 0.33, 300.0, 15.999, 100000.0, 7.26988130051e-09, 0.885157851892 },
      { 0.33, 300.0, 207.2, 0.0001, 0.485746951724, 234.095115798 },
      { 0.33, 300.0, 207.2, 0.3, 0.0088673604979, 4.37043244079 },
      { 0.33, 300.0, 207.2, 1.0, 0.0048186275383, 2.51450216432 },
      { 0.33, 300.0, 207.2, 3.0, 0.00252173868829, 1.6400701958 },
      { 0.33, 300.0, 207.2, 30.0, 0.000312450619095, 1.0627434485 },
      { 0.33, 300.0, 207.2, 1000.0, 9.41504406418e-06, 0.992507031265 },
      { 0.33, 300.0, 207.2, 20000.0, 4.70754265945e-07, 0.990443115097 },
      { 0.33, 300.0, 207.2, 100000.0, 9.4150854184e-08, 0.990278941971 },
      { 1.5, 300.0, 1.00794, 0.0001, 0.00159721348551, 398.798822227 },
      { 1.5, 300.0, 1.00794, 0.3, 2.9160995237e-05, 7.2846726274 },
      { 1.5, 300.0, 1.00794, 1.0, 1.59721349552e-05, 3.99462548358 },
      { 1.5, 300.0, 1.00794, 3.0, 9.22151652281e-06, 2.31395180305 },
      { 1.5, 300.0, 1.00794, 30.0, 2.91591912379e-06, 0.763947584911 },
      { 1.5, 300.0, 1.00794, 1000.0, 2.06553322726e-07, 0.274814396092 },
      { 1.5, 300.0, 1.00794, 20000.0, 1.04089402229e-08, 0.25107027613 },
      { 1.5, 300.0, 1.00794, 100000.0, 2.08183274586e-09, 0.250070291664 },
      { 1.5, 300.0, 15.999, 0.0001, 0.100998886874, 354.411769142 },
      { 1.5, 300.0, 15.999, 0.3, 0.00184397900602, 6.52177342087 },
      { 1.5, 300.0, 15.999, 1.0, 0.00100998646072, 3.63702592059 },
      { 1.5, 300.0, 15.999, 3.0, 0.000581341903192, 2.20473523054 },
      { 1.5, 300.0, 15.999, 30.0, 0.000106872281025, 1.06939873123 },
      { 1.5, 300.0, 15.999, 1000.0, 3.30437240872e-06, 0.890476599946 },
      { 1.5, 300.0, 15.999, 20000.0, 1.65224463264e-07, 0.885182895059 },
      { 1.5, 300.0, 15.999, 100000.0, 3.30448954886e-08, 0.884961242425 },
      { 1.5, 300.0, 207.2, 0.0001, 4.5174723798, 98.9314420943 },
      { 1.5, 300.0, 207.2, 0.3, 0.0747101845119, 2.03401598056 },
      { 1.5, 300.0, 207.2, 1.0, 0.0360872021036, 1.36947659909 },
      { 1.5, 300.0, 207.2, 3.0, 0.0139801783023, 1.12210189012 },
      { 1.5, 300.0, 207.2, 30.0, 0.00142619657391, 1.00355105464 },
      { 1.5, 300.0, 207.2, 1000.0, 4.27958054277e-05, 0.990730999334 },
      { 1.5, 300.0, 207.2, 20000.0, 2.13979072631e-06, 0.990352502727 },
      { 1.5, 300.0, 207.2, 100000.0, 4.27958145483e-07, 0.991089346868 },
      { 4.5, 300.0, 1.00794, 0.0001, 0.00829890391195, 230.241976405 },
      { 4.5, 300.0, 1.00794, 0.3, 0.000151516569641, 4.20991576861 },
      { 4.5, 300.0, 1.00794, 1.0, 8.29890521028e-05, 2.31390018022 },
      { 4.5, 300.0, 1.00794, 3.0, 4.79137665346e-05, 1.34913242785 },
      { 4.5, 300.0, 1.00794, 30.0, 1.46325930886e-05, 0.480702265854 },
      { 4.5, 300.0, 1.00794, 1000.0, 6.23950408891e-07, 0.258152471108 },
      { 4.5, 300.0, 1.00794, 20000.0, 3.12272678119e-08, 0.250236904393 },
      { 4.5, 300.0, 1.00794, 100000.0, 6.24546853655e-09, 0.249903617316 },
      { 4.5, 300.0, 15.999, 0.0001, 0.52445159083, 203.633141092 },
      { 4.5, 300.0, 15.999, 0.3, 0.00957324589297, 3.806316294 },
      { 4.5, 300.0, 15.999, 1.0, 0.00519285784943, 2.1954279867 },
      { 4.5, 300.0, 15.999, 3.0, 0.00269272332457, 1.43962289979 },
      { 4.5, 300.0, 15.999, 30.0, 0.000329124161635, 0.946224542485 },
      { 4.5, 300.0, 15.999, 1000.0, 9.91337432154e-06, 0.886744114281 },
      { 4.5, 300.0, 15.999, 20000.0, 4.95670675458e-07, 0.884996270757 },
      { 4.5, 300.0, 15.999, 100000.0, 9.91341360383e-08, 0.884952156125 },
      { 4.5, 300.0, 207.2, 0.0001, 10.599295001, 33.1298577911 },
      { 4.5, 300.0, 207.2, 0.3, 0.210158918776, 0.939348113317 },
      { 4.5, 300.0, 207.2, 1.0, 0.119843488299, 0.903719128205 },
      { 4.5, 300.0, 207.2, 3.0, 0.0426839323942, 0.95811168077 },
      { 4.5, 300.0, 207.2, 30.0, 0.00427944576098, 0.987132097563 },
      { 4.5, 300.0, 207.2, 1000.0, 0.000128386727348, 0.990238419625 },
      { 4.5, 300.0, 207.2, 20000.0, 6.41933651911e-06, 0.990238687526 },
      { 4.5, 300.0, 207.2, 100000.0, 1.28386730391e-06, 0.99205174294 },
  };

  //Checks the one-phonon part to 1e-5 and the total to tol (relative to the
  //total), returning the number of values checked:
  template<class TRefs>
  std::size_t checkRefs( const TRefs& rr, double tol )
  {
    std::size_t i = 0;
    const Ref * prev = nullptr;
    for ( auto& r : rr ) {
      ++i;
      if ( !prev || prev->tdebye != r.tdebye || prev->temp != r.temp
           || prev->mass != r.mass )
        std::cout << "TDebye=" << r.tdebye << "K T=" << r.temp
                  << "K M=" << r.mass << "u" << std::endl;
      prev = &r;
      NC::VDOS::VDOSDebyeXS xs( NC::DebyeTemperature{ r.tdebye },
                                NC::Temperature{ r.temp },
                                NC::AtomMass{ r.mass } );
      const NC::NeutronEnergy e{ r.u * NC::constant_boltzmann * r.tdebye };
      const auto p = xs.sigmaParts( e );
      const double tot = r.sigma1 + r.sigmamp;
      const double d1 = NC::ncabs( p.first - r.sigma1 ) / tot;
      const double dt = NC::ncabs( p.first + p.second - tot ) / tot;
      if ( !( d1 < 1e-5 && dt < tol ) ) {
        std::cout << "  FAIL at u=" << r.u << ": sigma1 " << p.first << " vs "
                  << r.sigma1 << ", total " << p.first + p.second << " vs "
                  << tot << std::endl;
        std::exit( 1 );
      }
    }
    return i;
  }

  //The correction for entries with a Debye spectrum per principal axis
  //(VDOSDebyeXS::ShapeCorrection_t):
  void testShapeCorrection()
  {
    using XS = NC::VDOS::VDOSDebyeXS;
    using Shapes = NC::VDOS::DisplacementShapes;
    using Entries = std::vector<Shapes::Entry>;
    //Weights: the reference shapes have 0.075 each, on one side only. A shape
    //with three equally spaced eigenvalues is shared evenly, and several
    //shapes are averaged by weight:
    auto wts = []( const Entries& e )
    {
      return XS::calcShapeCorrectionWeights( Shapes( e ) );
    };
    auto w0 = wts( { { 1.0, { 1.0, 1.0, 1.0 } } } );
    REQUIRE( w0.first == 0.0 && w0.second == 0.0 );
    auto w1 = wts( { { 1.0, { 0.75, 0.75, 1.5 } } } );
    REQUIRE( NC::floateq( w1.first, 0.075, 1e-13, 0.0 ) && w1.second < 1e-15 );
    auto w2 = wts( { { 1.0, { 0.5, 1.25, 1.25 } } } );
    REQUIRE( NC::floateq( w2.second, 0.075, 1e-13, 0.0 ) && w2.first < 1e-15 );
    auto w3 = wts( { { 1.0, { 0.6, 1.0, 1.4 } } } );
    REQUIRE( NC::floateq( w3.first, 0.032, 1e-12, 0.0 )
             && NC::floateq( w3.second, 0.032, 1e-12, 0.0 ) );
    auto w4 = wts( { { 3.0, { 0.75, 0.75, 1.5 } },
                     { 1.0, { 0.5, 1.25, 1.25 } } } );
    REQUIRE( NC::floateq( w4.first, 0.75 * 0.075, 1e-13, 0.0 )
             && NC::floateq( w4.second, 0.25 * 0.075, 1e-13, 0.0 ) );
    //Values (exact minus approximate multi-phonon part, per bound cross
    //section) from phonon expansions, for the Debye temperature 600 K: atoms
    //of 0.9985 and 13 neutron masses at 162 K and 360 K, at energies
    //u*k*600K. The fit follows them within 15% of the largest one (which is
    //less than 0.3% of the cross section):
    struct CorrRef { double amass, temp; bool soft; double u[4], val[4]; };
    const CorrRef corrrefs[] = {
      { 0.9985, 162.0, true, { 0.5, 1.0, 1.5, 2.5 },
        { 2.130334e-03, 3.100497e-03, 2.367065e-03, 8.921782e-04 } },
      { 0.9985, 162.0, false, { 0.5, 1.0, 1.5, 2.5 },
        { 3.664155e-03, 5.737206e-03, 5.609329e-03, 2.077315e-03 } },
      { 13.0, 360.0, true, { 0.5, 1.0, 1.5, 2.5 },
        { 1.833129e-05, 3.205215e-04, 4.961593e-04, 1.615367e-04 } },
      { 13.0, 360.0, false, { 0.5, 1.0, 1.5, 2.5 },
        { -2.218952e-06, 4.157670e-04, 8.117359e-04, 2.761445e-04 } } };
    const NC::DebyeTemperature td600{ 600.0 };
    for ( auto& r : corrrefs ) {
      const NC::AtomMass am{ r.amass * NC::const_neutron_mass_amu };
      const NC::Temperature temp{ r.temp };
      const NC::PairDD w = { r.soft ? 0.075 : 0.0, r.soft ? 0.0 : 0.075 };
      const XS xs( XS::ShapeCorrection_t{}, td600, temp, am, w );
      double vmax = 0.0;
      for ( double v : r.val )
        vmax = NC::ncmax( vmax, NC::ncabs( v ) );
      for ( int i = 0; i < 4; ++i ) {
        const NC::NeutronEnergy e{ r.u[i] * NC::constant_boltzmann * 600.0 };
        REQUIRE( NC::ncabs( xs.sigma( e ) - r.val[i] ) < 0.15 * vmax );
        REQUIRE( xs.sigmaParts( e ).first == 0.0 );
      }
      //Linear in the weights, and scaling with the Debye temperature:
      const XS xs2( XS::ShapeCorrection_t{}, NC::DebyeTemperature{ 300.0 },
                    NC::Temperature{ 0.5 * r.temp }, am,
                    NC::PairDD{ 3.0 * w.first, 3.0 * w.second } );
      const NC::NeutronEnergy e1{ NC::constant_boltzmann * 600.0 };
      REQUIRE( NC::floateq( xs2.sigma( NC::NeutronEnergy{ 0.5 * e1.dbl() } ),
                            3.0 * xs.sigma( e1 ), 1e-10, 0.0 ) );
      //Falls like 1/E above u=30 and like 1/sqrt(E) below u=0.001, and the
      //table follows it:
      const double kth = NC::constant_boltzmann * 600.0;
      REQUIRE( NC::floateq( xs.sigma( NC::NeutronEnergy{ 400.0 * kth } ) * 10.0,
                            xs.sigma( NC::NeutronEnergy{ 40.0 * kth } ),
                            1e-12, 0.0 ) );
      REQUIRE( NC::floateq( xs.sigma( NC::NeutronEnergy{ 1e-5 * kth } ),
                            10.0 * xs.sigma( NC::NeutronEnergy{ 1e-3 * kth } ),
                            1e-12, 0.0 ) );
      const auto table = xs.createXSTabulation();
      for ( auto u : NC::geomspace( 1e-6, 1e4, 150 ) ) {
        const double v = xs.sigma( NC::NeutronEnergy{ u * kth } );
        const double tv = NC::IsoXSEvaluator::oneShotEval( table, u * kth );
        REQUIRE( NC::ncabs( tv - v ) < 1e-2 * vmax + 1e-3 * NC::ncabs( v ) );
      }
    }
    //Nothing above 15 times the Debye temperature, or without weights:
    const NC::NeutronEnergy e0{ 0.05 };
    const NC::AtomMass mass{ 24.305 };
    REQUIRE( XS( XS::ShapeCorrection_t{}, td600, NC::Temperature{ 9001.0 },
                 mass, NC::PairDD{ 0.1, 0.1 } ).sigma( e0 ) == 0.0 );
    REQUIRE( XS( XS::ShapeCorrection_t{}, td600, NC::Temperature{ 300.0 },
                 mass, NC::PairDD{ 0.0, 0.0 } ).sigma( e0 ) == 0.0 );
    //The certain gain of the correction: proportional to the weights, large
    //for cold light atoms, falling with the mass, next to nothing for heavy
    //atoms and 0 above 15 times the Debye temperature:
    auto gain = [&td600]( double amu, double t, NC::PairDD w )
    {
      return XS::calcShapeCorrectionGain( td600, NC::Temperature{ t },
                                          NC::AtomMass{ amu }, w );
    };
    REQUIRE( gain( 1.008, 30.0, { 0.0, 0.0 } ) == 0.0 );
    REQUIRE( NC::floateq( gain( 1.008, 30.0, { 0.02, 0.05 } ),
                          0.02 * gain( 1.008, 30.0, { 1.0, 0.0 } )
                          + 0.05 * gain( 1.008, 30.0, { 0.0, 1.0 } ),
                          1e-13, 0.0 ) );
    const NC::PairDD soft{ 1.0, 0.0 }, stiff{ 0.0, 1.0 };
    REQUIRE( gain( 1.008, 30.0, soft ) > 0.5 );
    REQUIRE( gain( 1.008, 30.0, stiff ) > gain( 1.008, 30.0, soft ) );
    REQUIRE( gain( 1.008, 30.0, soft ) > gain( 6.94, 30.0, soft ) );
    REQUIRE( gain( 6.94, 30.0, soft ) > gain( 12.011, 30.0, soft ) );
    REQUIRE( gain( 12.011, 30.0, soft ) > gain( 24.305, 30.0, soft ) );
    REQUIRE( gain( 1.008, 30.0, soft ) > gain( 1.008, 300.0, soft ) );
    REQUIRE( gain( 207.2, 300.0, { 1.0, 1.0 } ) < 0.02 );
    REQUIRE( gain( 207.2, 1800.0, { 1.0, 1.0 } ) < 0.02 );
    REQUIRE( gain( 1.008, 9001.0, { 1.0, 1.0 } ) == 0.0 );
    std::cout << "Shape correction OK (reference values, tails, tabulation,"
              << " weights and gain)" << std::endl;
  }
}

int main()
{
  NCTests::catch_fpe();
  const auto i = checkRefs( refs, 1e-3 );
  std::cout << "All " << i << " values OK (one-phonon part to 1e-5, total to"
            << " 1e-3, relative to the total)" << std::endl;
  const auto ic = checkRefs( refs_crude, 1e-2 );
  std::cout << "All " << ic << " values for T/TDebye in [50,1000] OK"
            << " (one-phonon part to 1e-5, total to 1e-2)" << std::endl;
  //Tabulations vs direct evaluations, on a fine grid incl. both tails:
  double maxtab = 0.0;
  for ( std::size_t k = 0; k < sizeof(refs)/sizeof(refs[0]); k += 10 ) {
    const auto& r = refs[k];
    NC::VDOS::VDOSDebyeXS xs( NC::DebyeTemperature{ r.tdebye },
                              NC::Temperature{ r.temp },
                              NC::AtomMass{ r.mass } );
    const auto tbl = xs.createXSTabulation();
    for ( auto u : NC::geomspace( 1e-7, 1e4, 3001 ) ) {
      const NC::NeutronEnergy e{ u * NC::constant_boltzmann * r.tdebye };
      const double direct = xs.sigma( e );
      const double tab = NC::IsoXSEvaluator::oneShotEval( tbl, e.dbl() );
      maxtab = NC::ncmax( maxtab, NC::ncabs( tab / direct - 1.0 ) );
    }
  }
  nc_assert_always( maxtab < 2e-4 );
  std::cout << "Tabulations agree with direct evaluations to 2e-4" << std::endl;
  //Out of range:
  for ( auto m : { 0.9, 270.0 } ) {
    bool threw = false;
    try {
      NC::VDOS::VDOSDebyeXS( NC::DebyeTemperature{ 300.0 },
                             NC::Temperature{ 300.0 }, NC::AtomMass{ m } );
    } catch ( NC::Error::CalcError& ) {
      threw = true;
    }
    nc_assert_always( threw );
  }
  bool threw = false;
  try {
    //T/TDebye=1200, above maxTOverTDebye()=1000:
    NC::VDOS::VDOSDebyeXS( NC::DebyeTemperature{ 0.5 },
                           NC::Temperature{ 600.0 }, NC::AtomMass{ 50.0 } );
  } catch ( NC::Error::CalcError& ) {
    threw = true;
  }
  nc_assert_always( threw );
  std::cout << "Out of range inputs give CalcError" << std::endl;

  //The variants giving one part each (the one-phonon variant with its own
  //Debye-Waller terms, here equivalent to the usual factor), incl. their
  //tabulations (both tails):
  using XS = NC::VDOS::VDOSDebyeXS;
  double maxparts = 0.0;
  for ( double td : { 100.0, 300.0, 1000.0 } ) {
    for ( double t : { 20.0, 300.0 } ) {
      for ( double m : { 9.0, 207.0 } ) {
        const NC::DebyeTemperature tdebye{ td };
        const NC::Temperature temp{ t };
        const NC::AtomMass mass{ m };
        const XS xs( tdebye, temp, mass );
        const XS xsm( XS::MultiPhononOnly_t{}, tdebye, temp, mass );
        const std::vector<NC::PairDD> one = { { 1.0, 1.0 } };
        const std::vector<NC::PairDD> split = { { 0.25, 1.0 }, { 0.75, 1.0 } };
        const XS xs1( XS::OnePhononOnly_t{}, tdebye, temp, mass, tdebye, one );
        const XS xs1s( XS::OnePhononOnly_t{}, tdebye, temp, mass, tdebye, split );
        const auto tbl = xs.createXSTabulation();
        const auto tbl1 = xs1.createXSTabulation();
        const auto tblm = xsm.createXSTabulation();
        for ( auto u : NC::geomspace( 1e-6, 1e4, 301 ) ) {
          const NC::NeutronEnergy e{ u * NC::constant_boltzmann * td };
          const auto p = xs.sigmaParts( e );
          const auto p1 = xs1.sigmaParts( e );
          const auto pm = xsm.sigmaParts( e );
          nc_assert_always( pm.first == 0.0 && pm.second == p.second );
          nc_assert_always( p1.second == 0.0 );
          nc_assert_always( NC::floateq( p1.first, p.first, 1e-12, 0.0 ) );
          nc_assert_always( NC::floateq( xs1s.sigmaParts( e ).first, p.first,
                                         1e-12, 0.0 ) );
          const double tab = NC::IsoXSEvaluator::oneShotEval( tbl, e.dbl() );
          const double tabsum = NC::IsoXSEvaluator::oneShotEval( tbl1, e.dbl() )
            + NC::IsoXSEvaluator::oneShotEval( tblm, e.dbl() );
          maxparts = NC::ncmax( maxparts, NC::ncabs( tabsum / tab - 1.0 ) );
        }
      }
    }
  }
  nc_assert_always( maxparts < 2e-4 );
  //A larger Debye-Waller rate lowers the one-phonon part at high energies:
  {
    const NC::DebyeTemperature tdebye{ 300.0 };
    const NC::Temperature temp{ 300.0 };
    const NC::AtomMass mass{ 27.0 };
    const std::vector<NC::PairDD> t1 = { { 1.0, 1.0 } }, t2 = { { 1.0, 2.0 } };
    const NC::NeutronEnergy e{ 0.2 };
    nc_assert_always( XS( XS::OnePhononOnly_t{}, tdebye, temp, mass, tdebye, t2 )
                      .sigma( e )
                      < XS( XS::OnePhononOnly_t{}, tdebye, temp, mass, tdebye, t1 )
                      .sigma( e ) );
  }
  std::cout << "One- and multi-phonon variants OK (tabulations sum to the"
            << " total within 2e-4)" << std::endl;
  testShapeCorrection();
}
