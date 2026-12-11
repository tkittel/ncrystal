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

#include "NCTestQuery.hh"
#include "NCrystal/internal/utils/NCMsg.hh"
#include "NCrystal/internal/utils/NCString.hh"
#include "NCrystal/internal/utils/NCRandUtils.hh"
#include "NCrystal/internal/phys_utils/NCKinUtils.hh"
#include "NCrystal/internal/phys_utils/NCEqRefl.hh"
#include "NCrystal/internal/sgsym/NCSpaceGroup.hh"
#include "NCrystal/internal/sgsym/NCSymOp.hh"
#include "NCBrowseQuery.hh"
#include "NCTestCIFQuery.hh"
#include "NCQueryImpl.hh"

namespace NC = NCrystal;

namespace NCRYSTAL_NAMESPACE {
  namespace {
    //Objects of the query handle tests:
    struct TestHandleA final : QueryImpl::HandleBase {
      std::string text;
    };
    struct TestHandleB final : QueryImpl::HandleBase {
    };

    void queryimpl_kinutils( std::ostream& os )
    {
      //Dumps getAlphaMinus/getAlphaPlus/getBetaMinus/getBetaPlus on a grid of
      //ekin_div_kT values, with offsets landing densely around the two singular
      //points, for validation against an mpmath reference:
      const VectD evals = { 1e-6, 1e-3, 0.1, 1.0, 1e2, 1e4, 1e8 };
      const VectD offsets =
        { -2.0, -1.0, -0.5, -0.2, -0.1, -0.06, -0.055,
          -0.051, -0.05, -0.04, -0.02, -0.01, -0.001,
          -1e-4, -1e-6, -1e-9, -1e-12, -1e-15, 0.0,
          1e-15, 1e-12, 1e-9, 1e-6, 1e-4, 0.001, 0.01,
          0.02, 0.04, 0.05, 0.051, 0.055, 0.06, 0.1,
          0.2, 0.5, 1.0, 2.0, 5.0 };
      VectD ab_e, ab_beta, ab_aminus, ab_aplus;
      VectD bb_e, bb_alpha, bb_bminus, bb_bplus;
      for ( auto e_val : evals ) {
        const EDivKT e{ e_val };
        for ( auto x : offsets ) {
          //alpha_minus/alpha_plus(e,beta), beta=x*e, singular at x=0.
          //Valid domain needs beta>=-e (kk=e+beta>=0), i.e. x>=-1:
          if ( x >= -1.0 ) {
            const double beta = x*e.dbl();
            ab_e.push_back(e.dbl());
            ab_beta.push_back(beta);
            ab_aminus.push_back( getAlphaMinus(e,beta) );
            ab_aplus.push_back( getAlphaPlus(e,beta) );
          }
          //beta_minus/beta_plus(e,alpha), alpha=(4+x)*e, singular at
          //x=0. Valid domain needs alpha>=0, i.e. x>=-4 (always true
          //here since offsets>=-2):
          {
            const double alpha = (4.0+x)*e.dbl();
            bb_e.push_back(e.dbl());
            bb_alpha.push_back(alpha);
            bb_bminus.push_back( getBetaMinus(e,alpha) );
            bb_bplus.push_back( getBetaPlus(e,alpha) );
          }
        }
      }
      os << "{\"alphabounds\":{\"e\":";
      streamJSON(os,ab_e);
      os << ",\"beta\":";
      streamJSON(os,ab_beta);
      os << ",\"aminus\":";
      streamJSON(os,ab_aminus);
      os << ",\"aplus\":";
      streamJSON(os,ab_aplus);
      os << "},\"betabounds\":{\"e\":";
      streamJSON(os,bb_e);
      os << ",\"alpha\":";
      streamJSON(os,bb_alpha);
      os << ",\"bminus\":";
      streamJSON(os,bb_bminus);
      os << ",\"bplus\":";
      streamJSON(os,bb_bplus);
      os << "}}";
    }
  }
}

void NC::TestQuery::JSONQuery( std::ostream& os, const Query& query,
                               const QueryArrays& arrays )
{
  auto invalid = [&query](const char * reason){
    std::ostringstream ss;
    ss << "Invalid test query: ";
    streamJSON( ss, query );//trick: use streamJSON for easy format.
    if ( reason )
      ss<< " ("<<reason<<')';
    NCRYSTAL_THROW( BadInput, ss.str() );
  };
  if ( query.size() < 2 || query.front() != "test" )
    invalid(nullptr);
  //shift off the "test" and key entries:
  const auto& key = query.at(1).trimmed();
  auto arg = [&query]( std::size_t i ) { return query.at(i+2); };
  const std::size_t nargs = static_cast<std::size_t>(query.size()-2);

  constexpr auto sv_list = StrView::make("list");
  constexpr auto sv_mathval = StrView::make("mathval");
  constexpr auto sv_kinutils = StrView::make("kinutils");
  constexpr auto sv_browsefacts = StrView::make("browsefactories");
  constexpr auto sv_eqrefl = StrView::make("eqrefl");
  constexpr auto sv_jsontest = StrView::make("jsontest");
  constexpr auto sv_wl2ekin = StrView::make("wl2ekin");
  constexpr auto sv_ekin2wl = StrView::make("ekin2wl");
  constexpr auto sv_tryparse = StrView::make("tryparse");
  constexpr auto sv_inputarray = StrView::make("inputarray");
  constexpr auto sv_cifstructure = StrView::make("cifstructure");
  constexpr auto sv_handlestore = StrView::make("handlestore");
  constexpr auto sv_handleget = StrView::make("handleget");
  constexpr auto sv_warning = StrView::make("warning");
  constexpr auto sv_inputtext = StrView::make("inputtext");
  constexpr auto sv_hugearrayerror = StrView::make("hugearrayerror");
  if ( key == sv_list ) {
    if ( nargs != 0 )
      invalid("no arguments should come after: [\"test\",\"list\"]");
    os<<"[\"mathval\", \"kinutils\", \"browsefactories\", \"eqrefl\","
      " \"jsontest\", \"wl2ekin\", \"ekin2wl\", \"tryparse\","
      " \"inputarray\", \"cifstructure\", \"handlestore\", \"handleget\","
      " \"warning\", \"inputtext\", \"hugearrayerror\"]";
  } else if ( key == sv_hugearrayerror ) {
    //["test","hugearrayerror",N]: writes N arrays with streamJSONHugeDblVect,
    //then fails (BadInput):
    auto n = ( nargs == 1 ? arg(0).toUInt64() : NullOpt );
    if ( !n.has_value() || n.value() > 100 )
      invalid( "correct usage: [\"test\",\"hugearrayerror\",N] with N"
               " at most 100" );
    os << '[';
    for ( std::uint64_t i = 0; i < n.value(); ++i ) {
      os << ( i ? "," : "" );
      streamJSONHugeDblVect( os, VectD{ 1.0, 2.0 } );
    }
    NCRYSTAL_THROW( BadInput, "Failure after writing huge arrays" );
  } else if ( key == sv_inputtext ) {
    //["test","inputtext",TXT1,TXT2,...]: the length and text of the items,
    //as [[length,text],...]:
    if ( nargs == 0 )
      invalid( "correct usage: [\"test\",\"inputtext\",TXT1,TXT2,...]" );
    os << '[';
    for ( auto i : ncrange( nargs ) ) {
      const std::string t = arg(i).to_string();
      os << ( i ? ",[" : "[" ) << t.size() << ',';
      streamJSON( os, t );
      os << ']';
    }
    os << ']';
  } else if ( key == sv_warning ) {
    //["test","warning",MSG,...]: emits each MSG as a warning, result null:
    if ( nargs == 0 )
      invalid( "correct usage: [\"test\",\"warning\",MSG,...]" );
    for ( auto i : ncrange( nargs ) )
      NCRYSTAL_WARN( arg(i) );
    os << "null";
  } else if ( key == sv_inputarray ) {
    //["test","inputarray"] with the arrays ARR1,ARR2,...: size and sum of
    //each array, as [[n1,sum1],...]:
    if ( nargs != 0 || arrays.empty() )
      invalid( "correct usage: [\"test\",\"inputarray\"] with the arrays"
               " ARR1,ARR2,..." );
    os << '[';
    for ( auto i : ncrange( arrays.size() ) ) {
      const auto& v = arrays[i];
      StableSum sum;
      for ( auto x : v )
        sum.add( x );
      os << ( i ? ",[" : "[" ) << v.size() << ',';
      streamJSON( os, sum.sum() );
      os << ']';
    }
    os << ']';
  } else if ( key == sv_handlestore ) {
    //["test","handlestore","A",TEXT] or ["test","handlestore","B"]: a new
    //query handle of a TestHandleA with TEXT or of a TestHandleB, result
    //{"handle":ID}:
    const bool isA = ( nargs == 2 && arg(0) == "A" );
    if ( !isA && !( nargs == 1 && arg(0) == "B" ) )
      invalid( "correct usage: [\"test\",\"handlestore\",\"A\",TEXT] or"
               " [\"test\",\"handlestore\",\"B\"]" );
    std::string id;
    if ( isA ) {
      auto h = std::make_shared<TestHandleA>();
      h->text = arg(1).to_string();
      id = QueryImpl::addHandle( std::move( h ) );
    } else {
      id = QueryImpl::addHandle( std::make_shared<TestHandleB>() );
    }
    os << "{\"handle\":";
    streamJSON( os, id );
    os << '}';
  } else if ( key == sv_handleget ) {
    //["test","handleget",ID]: the TEXT of the TestHandleA of handle ID:
    if ( nargs != 1 )
      invalid( "correct usage: [\"test\",\"handleget\",ID]" );
    streamJSON( os, QueryImpl::getHandle<TestHandleA>( arg(0) ).text );
  } else if ( key == sv_cifstructure ) {
    cifStructureQuery( os, query );
  } else if ( key == sv_tryparse ) {
    //["test","tryparse","setting"|"symop","RAWDATA",STR]: the outcome of
    //SpaceGroup::tryParse (in strict mode) or SymOp::tryParse for STR, as
    //{"result":"70:1","error_msg":null} or {"result":null,"error_msg":".."}:
    if ( nargs != 3 || ( arg(0) != "setting" && arg(0) != "symop" )
         || arg(1) != "RAWDATA" )
      invalid( "correct usage: [\"test\",\"tryparse\",\"setting|symop\","
               "\"RAWDATA\",STR]" );
    Optional<std::string> result;
    std::string msg;
    if ( arg(0) == "setting" ) {
      const auto r = SpaceGroup::tryParse( arg(2),
                                           SpaceGroupParseMode::Strict );
      if ( r.setting.has_value() )
        result = r.setting.value().toString();
      msg = r.errorMsg;
    } else {
      const auto r = SymOp::tryParse( arg(2) );
      if ( r.op.has_value() ) {
        std::ostringstream ss;
        ss << r.op.value();
        result = ss.str();
      }
      msg = r.errorMsg;
    }
    os << "{\"result\":";
    if ( result.has_value() )
      streamJSON( os, result.value() );
    else
      os << "null";
    os << ",\"error_msg\":";
    if ( msg.empty() )
      os << "null";
    else
      streamJSON( os, msg );
    os << '}';
  } else if ( key == sv_eqrefl ) {
    //["test","eqrefl",MODE,SG,"h1,k1,l1","h2,k2,l2",...]: For each
    //requested hkl, return the list of reflections considered
    //symmetry-equivalent by NCrystal for the space group setting SG
    //(parsed in MODE "strict" or "relaxed", cf. SpaceGroupParseMode; e.g.
    //"166:r" for rhombohedral axes), one of each Friedel pair (-h,-k,-l
    //is implied).
    const auto usage = ( "correct usage: [\"test\",\"eqrefl\","
                         "\"strict|relaxed\",SG,"
                         "\"h0,k0,l0\",\"h1,k1,l1\",...]" );

    if ( nargs < 3 || ( arg(0) != "strict" && arg(0) != "relaxed" ) )
      invalid( usage );
    const SpaceGroup sg( arg(1), ( arg(0) == "strict"
                                   ? SpaceGroupParseMode::Strict
                                   : SpaceGroupParseMode::Relaxed ) );
    EqRefl eqrefl( sg );
    os << '[';
    for ( auto i : ncrange( std::size_t(2), nargs ) ) {
      auto parts = arg(i).splitTrimmed(',');
      int hkl[3];
      for ( auto j : ncrange( 3 ) ) {
        auto x = ( parts.size() == 3 ? parts.at(j).toInt32() : NullOpt );
        if ( !x.has_value() )
          invalid( usage );
        hkl[j] = x.value();
      }
      os << ( i>2 ? ",[" : "[" );
      bool first = true;
      for ( auto& e : eqrefl.getEquivalentReflections( hkl[0], hkl[1],
                                                       hkl[2] ) ) {
        os << ( first ? "[" : ",[" )
           << e.h << ',' << e.k << ',' << e.l << ']';
        first = false;
      }
      os << ']';
    }
    os << ']';
  } else if ( key == sv_jsontest ) {
    //["test","jsontest",BITS1,BITS2,...]: doubles given by their IEEE 754
    //bit patterns (as decimal integers), written by streamJSON one at a
    //time and as an array by streamJSONHugeDblVect (which only uses its
    //fallback unless huge arrays are enabled): {"scalar":[..],"array":[..]}
    static_assert( sizeof(double) == sizeof(std::uint64_t), "" );
    VectD v;
    v.reserve( nargs );
    for ( auto i : ncrange( nargs ) ) {
      auto bits = arg(i).toUInt64();
      if ( !bits.has_value() )
        invalid( "correct usage: [\"test\",\"jsontest\",BITS1,...] with"
                 " IEEE 754 bit patterns of doubles as decimal integers" );
      double x;
      std::memcpy( &x, &bits.value(), sizeof(x) );
      v.push_back( x );
    }
    os << "{\"scalar\":[";
    for ( auto i : ncrange( v.size() ) ) {
      if ( i )
        os << ',';
      streamJSON( os, v[i] );
    }
    os << "],\"array\":";
    streamJSONHugeDblVect( os, std::move( v ) );
    os << '}';
  } else if ( key == sv_browsefacts ) {
    if ( nargs != 0 )
      invalid("no arguments should come after:"
              " [\"test\",\"browsefactories\"]");
    BrowseQuery::browseFactories( os );
  } else if ( key == sv_kinutils ) {
    if ( nargs != 0 )
      invalid("no arguments should come after:"
              " [\"test\",\"kinutils\"]");
    queryimpl_kinutils( os );
  } else if ( key == sv_mathval ) {
    if ( nargs != 1 || arg(0) != "kpowx" )
      invalid("Only supported mathval arg is for now [\"kpowx\"]");
    VectD testsamplek = { 1e-300, 1e-200, 1e-30, 1e-10, 1e-3, 0.5,
      0.95, 0.99,
      1.0-1.1e-4, 1.0-1e-4, 1.0-0.9e-4, 1.0,
      1.0+1.1e-4, 1.0+1e-4, 1.0+0.9e-4,
      1.01, 2.0, 1e2, 1e5, 1e30, 1e200, 1e300 };
    VectD testsampleR = { 1e-300,1e-20,1e-5,1e-2,0.1,0.5,0.9,
                          0.9899,0.9901,1.0-1e-5,1.0-1e-10,1.0 };
    VectD testsample;
    testsample.reserve( testsamplek.size() * testsampleR.size() );
    for ( auto& k : testsamplek ) {
      for ( auto& R : testsampleR )
        testsample.push_back(randKPowX( k, std::log(k), R ));
    }

    os << "{\"sample_kpowx\":{";
    os << "\"k\":";
    streamJSON(os,testsamplek);
    os << ",\"R\":";
    streamJSON(os,testsampleR);
    os << ",\"samples\":";
    streamJSON(os,testsample);
    os<<"}}";
  } else if ( isOneOf(key,sv_wl2ekin,sv_ekin2wl) ) {
    double val = ( nargs == 1
                   ? arg(0).toDbl().value_or(-1.0)
                   : -1.0 );
    if ( !(val>=0.0) )
      invalid( key==sv_wl2ekin
               ? "correct usage: [\"test\",\"wl2ekin\",VALUE_ANGSTROM]"
               : "correct usage: [\"test\",\"ekin2wl\",VALUE_EV]" );
    streamJSON( os, ( key==sv_wl2ekin
                      ? wl2ekin( val )
                      : ekin2wl( val ) ) );
  } else {
    invalid(nullptr);
  }
}
