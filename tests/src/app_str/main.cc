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

#include "NCrystal/internal/utils/NCString.hh"
#include "NCrystal/internal/utils/NCMath.hh"
#include "NCrystal/internal/utils/NCRandUtils.hh"
#include <iostream>
#include <sstream>
#include <limits>
#include <cstring>
#include <cstdio>

namespace NC = NCrystal;
#define REQUIRE(x) nc_assert_always(__LINE__ && x)

void dump(const char* settings,
          const std::string& s,
          const std::vector<std::string>& result)
{
  std::cout << '"' << s << "\" splits to "<<result.size()<<" parts (settings: "<<settings<<"):"<<std::endl;
  for (std::size_t i = 0; i<result.size(); ++i)
    std::cout << "       -->  \"" << result.at(i) << '"' << std::endl;
}

void test_split()
{
  std::vector<std::string> parts;
  std::string s;

  s="";
  NC::split(parts,s);
  dump("no options",s,parts);

  s="";
  NC::split(parts,s,0,';');
  dump("sep=;",s,parts);

  s="   ";
  NC::split(parts,s,0,';');
  dump("sep=;",s,parts);

  s="   ";
  NC::split(parts,s);
  dump("no options",s,parts);

  s="  hej med dig \t lala\t";
  NC::split(parts,s);
  dump("no options",s,parts);

  s=";hej;med;;dig;";
  NC::split(parts,s,0,';');
  dump("sep=;",s,parts);

  s=";hej;med; dig;;;hejsa";
  NC::split(parts,s,0,';');
  dump("sep=;",s,parts);

  s="hej;med;dig;";
  NC::split(parts,s,1,';');
  dump("maxsplit 1;sep=;",s,parts);

  s="hej med dig";
  NC::split(parts,s,1);
  dump("maxsplit 1",s,parts);

  s=" hej med dig";
  NC::split(parts,s,1);
  dump("maxsplit 1",s,parts);

  s=" hej med dig ";
  NC::split(parts,s,1);
  dump("maxsplit 1",s,parts);

  s="temp=77.0";
  NC::split(parts,s,0,'=');
  dump("sep='='",s,parts);
}

void require_bad_dbl(const char * c) {
  bool bad = false;
  try {
    NC::str2dbl(c);
  } catch ( NC::Error::BadInput& e ) {
    bad = true;
  }
  REQUIRE(bad);
}
void require_bad_int(const char * c) {
  bool bad = false;
  try {
    NC::str2int(c);
  } catch ( NC::Error::BadInput& e ) {
    bad = true;
  }
  REQUIRE(bad);
}
void require_bad_int32(const char * c) {
  bool bad = false;
  try {
    NC::str2int32(c);
  } catch ( NC::Error::BadInput& e ) {
    bad = true;
  }
  REQUIRE(bad);
}
void require_bad_int64(const char * c) {
  bool bad = false;
  try {
    NC::str2int64(c);
  } catch ( NC::Error::BadInput& e ) {
    bad = true;
  }
  REQUIRE(bad);
}
void require_bad_uint64(const char * c) {
  bool bad = false;
  try {
    NC::str2uint64(c);
  } catch ( NC::Error::BadInput& e ) {
    bad = true;
  }
  REQUIRE(bad);
}


void test_misc() {
  REQUIRE(!NC::isSimpleASCII("something\tsdf",NC::AllowTabs::No,NC::AllowNewLine::No));
  REQUIRE(!NC::isSimpleASCII("something\nsdf",NC::AllowTabs::No,NC::AllowNewLine::No));
  REQUIRE(!NC::isSimpleASCII("something\rsdf",NC::AllowTabs::No,NC::AllowNewLine::No));
  REQUIRE( NC::isSimpleASCII("something\t sdf",NC::AllowTabs::Yes,NC::AllowNewLine::No));
  REQUIRE( NC::isSimpleASCII("something\n sdf",NC::AllowTabs::No,NC::AllowNewLine::Yes));
  REQUIRE( NC::isSimpleASCII("something\r sdf",NC::AllowTabs::No,NC::AllowNewLine::Yes));
  REQUIRE( NC::isSimpleASCII("some\tthing\n sdf",NC::AllowTabs::Yes,NC::AllowNewLine::Yes));

  std::string t;
  t = "bla";NC::trim(t);REQUIRE(t=="bla");
  t = "\rbla";NC::trim(t);REQUIRE(t=="bla");
  t = "bla\t\n";NC::trim(t);REQUIRE(t=="bla");
  t = "\t\nb la\r";NC::trim(t);REQUIRE(t=="b la");
  t = "\t\nb l\t\na\r";NC::trim(t);REQUIRE(t=="b l\t\na");
  t = "b  la";NC::trim(t);REQUIRE(t=="b  la");
  t = " b l a ";NC::trim(t);REQUIRE(t=="b l a");

  REQUIRE(NC::startswith("hejsa","hej"));
  REQUIRE(!NC::startswith(" hejsa","hej"));
  REQUIRE(NC::startswith("hejsa",""));
  REQUIRE(NC::startswith("",""));
  REQUIRE(!NC::startswith("\n","\r"));
  REQUIRE(!NC::startswith("hej","hejsa"));

  REQUIRE(NC::contains("hejsa",'h'));
  REQUIRE(NC::contains("hejsa","h"));
  REQUIRE(NC::contains("hejsa","hej"));
  REQUIRE(NC::contains("hejsa","ejsa"));
  REQUIRE(!NC::contains("hejsa\n sdfsdf ds f$%^&^  \n lala","t"));
  REQUIRE(!NC::contains("hejsa\n sdfsdf ds f$%^&^  \n lala",'t'));
  REQUIRE(NC::contains("hejsa\n sdfsdf ds f$%^&^  \n lala","$"));
  REQUIRE(NC::contains("hejsa\n sdfsdf ds f$%^&^  \n lala",'$'));
  REQUIRE(!NC::contains("hejsa",'\0'));
  REQUIRE(!NC::contains("",'\0'));
  REQUIRE(NC::contains("",""));
  REQUIRE(NC::contains("sdfsdf",""));

  //Check if any of the chars in "needles" is present in the string (haystack):
  REQUIRE(NC::contains_any("sdfsdf","456457d"));
  REQUIRE(!NC::contains_any("","456457d"));
  REQUIRE(!NC::contains_any("sdfsd",""));
  REQUIRE(!NC::contains_any("hejsa","HEJSA"));
  REQUIRE(NC::contains_any("hej med dig!","'{}![]"));

  std::cout<<"Testing str2dbl"<<std::endl;
  REQUIRE(NC::str2dbl("2.0")==2.0);
  REQUIRE(NC::str2dbl("2.0e-3")==2.0e-3);
  REQUIRE(NC::str2dbl("-2.0E-3")==-2.0e-3);
  REQUIRE(NC::str2dbl("-1E-3")==-1.0e-3);
  require_bad_dbl("2.0a");
  require_bad_dbl(" 2.0");
  require_bad_dbl("2.0 ");
  require_bad_dbl("2e.0");
  require_bad_dbl("e-3");

  //Not sure if these should actually work or not, but they seem not to with gcc
  //6.3.1 so we put a test here for now. If they fail on some platforms, we
  //might have to add code in NC::str2dbl looking for strings like infinity
  //strings (to get consistent behaviour everywhere):

  REQUIRE(NC::ncisinf(NC::str2dbl("inf")));
  require_bad_dbl("\tinf");
  require_bad_dbl("\tINF");
  require_bad_dbl("  \t  inf");
  require_bad_dbl(" \t INF");
  require_bad_dbl("inf ");
  require_bad_dbl("INF ");
  require_bad_dbl("infinity");
  require_bad_dbl("INFINITY");

  std::cout<<"Testing str2int"<<std::endl;
  REQUIRE(NC::str2int("-1")==-1);
  REQUIRE(NC::str2int("34545")==34545);
  REQUIRE(NC::str2int("000")==0);
  require_bad_int("2.0");
  require_bad_int("1e2");
  require_bad_int("0.1");
  require_bad_int("2 ");
  require_bad_int(" 2");

  std::cout<<"Testing str2int32"<<std::endl;

  REQUIRE(NC::str2int32("-1")==-1);
  REQUIRE(NC::str2int32("34545")==34545);
  REQUIRE(NC::str2int32("000")==0);
  require_bad_int32("2.0");
  require_bad_int32("1e2");
  require_bad_int32("0.1");
  require_bad_int32("2 ");
  require_bad_int32(" 2");
  std::cout<<"Testing str2int32 out of bound values"<<std::endl;
  require_bad_int32("3000000000");
  require_bad_int32("-3000000000");

  std::cout<<"Testing str2int64"<<std::endl;
  REQUIRE(NC::str2int64("-1")==-1);
  REQUIRE(NC::str2int64("34545")==34545);
  REQUIRE(NC::str2int64("000")==0);
  REQUIRE(NC::str2int64("3000000000")==3000000000LL);
  REQUIRE(NC::str2int64("-3000000000")==-3000000000LL);
  require_bad_int64("2.0");
  require_bad_int64("1e2");
  require_bad_int64("0.1");
  require_bad_int64("2 ");
  require_bad_int64(" 2");

  std::cout<<"Testing str2int64 out of bound values"<<std::endl;
  REQUIRE(NC::str2int64("3000000000000")==3000000000000ULL);
  REQUIRE(NC::str2int64("-3000000000000")==-3000000000000LL);
  REQUIRE(NC::str2int64("9223372036854775807")==9223372036854775807LL);
  require_bad_int64("9223372036854775808");
  REQUIRE(NC::str2int64("-9223372036854775807")==-9223372036854775807LL);
  constexpr std::int64_t minvalint64 = -9223372036854775807LL;
  REQUIRE(NC::str2int64("-9223372036854775808")==(minvalint64-1));
  require_bad_int64("-9223372036854775809");

  std::cout<<"Testing str2uint64"<<std::endl;
  REQUIRE(NC::str2uint64("34545")==34545);
  REQUIRE(NC::str2uint64("000")==0);
  REQUIRE(NC::str2uint64("3000000000")==3000000000ULL);
  REQUIRE(NC::str2uint64("3000000000000")==3000000000000ULL);
  require_bad_uint64("2.0");
  require_bad_uint64("1e2");
  require_bad_uint64("0.1");
  require_bad_uint64("2 ");
  require_bad_uint64(" 2");
  require_bad_uint64("-1");
  require_bad_uint64("-3000000000000");
  require_bad_uint64("-3000000000");
  std::cout<<"Testing str2uint64 out of bound values"<<std::endl;
  REQUIRE(NC::str2uint64("18446744073709551615")==18446744073709551615ULL);
  require_bad_uint64("18446744073709551616");
  REQUIRE(NC::str2uint64("9223372036854775808")==9223372036854775808ULL);
}

namespace {
  //Str2DblConverter must agree with safe_str2dbl and str2dbl on everything
  //(values, failures and exception messages), also when good and bad inputs
  //are interleaved:
  struct ConverterCheck {
    NC::Str2DblConverter conv;
    std::size_t nchecks = 0;
    void check( const std::string& s )
    {
      double v1(0.0);
      const bool ok1 = NC::safe_str2dbl( s, v1 );
      const auto r2 = conv.tryConvert( s );
      REQUIRE( ok1 == r2.has_value() );
      const double v2 = r2.value_or( 0.0 );
      if ( ok1 )
        REQUIRE( NC::ncisnan(v1) ? NC::ncisnan(v2)
                 : std::memcmp( &v1, &v2, sizeof(double) ) == 0 );
      std::string e1, e2;
      try {
        NC::str2dbl( s );
      } catch ( NC::Error::BadInput& e ) {
        e1 = e.what();
      }
      try {
        conv.convert( s );
      } catch ( NC::Error::BadInput& e ) {
        e2 = e.what();
      }
      REQUIRE( e1 == e2 );
      ++nchecks;
    }
  };
}

void test_str2dblconverter()
{
  ConverterCheck cc;
  const char * fixed[] = {
    "2.0", "2.0e-3", "-2.0E-3", "-1E-3", "2.0a", " 2.0", "2.0 ", "2e.0", "e-3",
    "inf", "-inf", "+inf", "INF", "+INF", "-INF", "nan", "NaN", "NAN", "-nan",
    "infinity", "INFINITY", "\tinf", "inf ", "", "-", "+", ".", "1e", "1e+",
    "0x1p3", "0x10", "1,5", "1.5.2", "--1", "+-1", "0", "-0", "-0.0", "+0.",
    ".5", "5.", "00012", "1_000", "\t1", "1\n", "1e308", "1e309", "-1e309",
    "1.7976931348623157e308", "1.7976931348623159e308",
    "2.2250738585072014e-308", "4.94066e-324", "5e-324", "1e-320", "1e-301",
    "1.123456789123456789e-315", "-5e-320", "1e-400", "1e-3001",
    "3.14159265358979323846264338327950288419716939937510582097494459",
  };
  for ( auto s : fixed )
    cc.check( s );

  //Random bit patterns (all exponents, denormals, inf, nan) in several formats,
  //and random strings of number characters (mostly invalid):
  NC::RandXRSRImpl rng( 12345 );
  const char * fmtstrs[] = { "%.17g", "%.6e", "%g", "%.3f", "%a" };
  for ( int i = 0; i < 20000; ++i ) {
    const std::uint64_t bits = rng.genUInt64();
    double x;
    std::memcpy( &x, &bits, sizeof(double) );
    std::ostringstream ss;
    ss << NC::fmt( x );
    cc.check( ss.str() );
    for ( auto fs : fmtstrs ) {
      char buf[512];//"%.3f" of 1e308 needs ~315 chars
      std::snprintf( buf, sizeof(buf), fs, x );
      cc.check( buf );
    }
    const char chars[] = "0123456789.eE+-";
    std::string s;
    const auto n = 1 + rng.genUInt64() % 8;
    for ( std::uint64_t j = 0; j < n; ++j )
      s += chars[ rng.genUInt64() % ( sizeof(chars) - 1 ) ];
    cc.check( s );
  }

  //Subnormals round-trip exactly through fmt and str2dbl (some stream
  //implementations fail to read them, cf. raw_str2dbl):
  for ( int i = 0; i < 2000; ++i ) {
    const std::uint64_t bits = rng.genUInt64() & ( ( std::uint64_t(1) << 52 ) - 1 );
    double x;
    std::memcpy( &x, &bits, sizeof(double) );
    if ( i % 2 )
      x = -x;
    std::ostringstream ss;
    ss << NC::fmt( x );
    const std::string str = ss.str();
    REQUIRE( NC::str2dbl( str ) == x );
  }

  //Still agrees after being moved:
  NC::Str2DblConverter conv2( std::move( cc.conv ) );
  cc.conv = std::move( conv2 );
  for ( auto s : fixed )
    cc.check( s );
  std::cout << "Str2DblConverter agrees with str2dbl in "
            << cc.nchecks << " checks" << std::endl;
}

void test_cmpnatural() {
  using namespace std::string_literals;
  auto esc = []( const std::string& s )
  {
    std::ostringstream ss;
    for ( char c : s ) {
      const auto u = static_cast<unsigned char>( c );
      if ( u >= 32 && u < 127 )
        ss << c;
      else
        ss << "\\x" << "0123456789ABCDEF"[u/16] << "0123456789ABCDEF"[u%16];
    }
    return ss.str();
  };
  const std::string z30( 30, '0' ), n40( 40, '9' );
  //Pairs with a strictly before b:
  const std::vector<std::pair<std::string,std::string>> ordered = {
    {"X2","X10"}, {"X9","X10"}, {"X9999","X10000"}, {"X01","X1"},
    {"X1","X001a"}, {"","a"}, {"","0"}, {"Al","Al2"}, {"Al2","Alb"},
    {"Ti2","Ti/Re"}, {"a1","a!"}, {"0","00"}, {"00","1"}, {"1a","a"},
    {"a00b","a0b"}, {"a0b","a1"}, {"X1Y2","X1Y10"}, {"X2Y1","X10Y0"},
    {"x99999999999999999999","x100000000000000000000"},
    {"x18446744073709551616","x18446744073709551617"},
    //Bytes beyond ASCII, and digits before other bytes:
    {"a~","a\x80"}, {"a\x80","a\xFF"}, {"a9","a\xFF"}, {"a0","a\0"s},
    {"a0","a/"}, {"a0","a:"}, {"a/","a:"},
    //Embedded zero bytes, also in ties:
    {"a\0b"s,"a\0c"s}, {"a\0" "01"s,"a\0" "1"s}, {"x01\0"s,"x1\0"s},
    //Leading zeros and ties:
    {"X"+z30+"1","X2"}, {"X2","X"+z30+"10"}, {"0","0000"}, {"0000","1"},
    {"a01b02","a01b2"}, {"a01b2","a1b02"}, {"a1b02","a1b2"},
    //Prefixes:
    {"X","X0"}, {"X1","X1a"}, {"X01","X1a"}, {"X1","X01a"},
    //Long numbers:
    {"x"+n40+"8","x"+n40+"9"}, {"x"+n40,"x1"+std::string(40,'0')},
  };
  for ( auto& e : ordered ) {
    std::cout << "cmpNatural: \"" << esc( e.first ) << "\" < \""
              << esc( e.second ) << '"' << std::endl;
    REQUIRE( NC::cmpNatural( e.first, e.second ) );
    REQUIRE( !NC::cmpNatural( e.second, e.first ) );
    REQUIRE( !NC::cmpNatural( e.first, e.first ) );
    REQUIRE( !NC::cmpNatural( e.second, e.second ) );
  }

  //Reference implementation: keys with digit runs as (0,ndigits,digits)
  //after removing leading zeros and other bytes as (1,byte), ties broken by
  //normal string cmp:
  auto refKey = []( const std::string& s )
  {
    std::vector<std::tuple<int,std::size_t,std::string>> key;
    auto isDigit = []( char c ) { return c >= '0' && c <= '9'; };
    std::size_t i = 0;
    while ( i < s.size() ) {
      if ( !isDigit( s[i] ) ) {
        key.emplace_back( 1, static_cast<unsigned char>( s[i++] ), "" );
        continue;
      }
      std::size_t e = i;
      while ( e < s.size() && isDigit( s[e] ) )
        ++e;
      std::string d = s.substr( i, e - i );
      d.erase( 0, std::min( d.find_first_not_of( '0' ), d.size() - 1 ) );
      key.emplace_back( 0, d.size(), d );
      i = e;
    }
    return key;
  };
  auto refLess = [&refKey]( const std::string& a, const std::string& b )
  {
    const auto ka = refKey( a ), kb = refKey( b );
    return ka != kb ? ka < kb : a < b;
  };

  //Random strings:
  NC::RandXRSRImpl rng( 12345 );
  auto rnd = [&rng]( std::size_t n )
  {
    return static_cast<std::size_t>( rng.genUInt64() % n );
  };
  const std::string alphabet = "0000012Xa/: ~\0\xFF"s;
  NC::VectS v;
  for ( int i = 0; i < 20000; ++i ) {
    std::string s;
    for ( auto k = rnd( 9 ); k > 0; --k )
      s += alphabet.at( rnd( alphabet.size() ) );
    v.push_back( s );
  }
  //Agreement with the reference implementation:
  for ( int i = 0; i < 20000; ++i ) {
    const auto& a = v.at( rnd( v.size() ) );
    const auto& b = v.at( rnd( v.size() ) );
    REQUIRE( NC::cmpNatural( a, b ) == refLess( a, b ) );
  }
  //Consistent order (distinct strings sorted, then checked in pairs):
  std::sort( v.begin(), v.end() );
  v.erase( std::unique( v.begin(), v.end() ), v.end() );
  std::sort( v.begin(), v.end(), []( const std::string& a,
                                     const std::string& b )
  { return NC::cmpNatural( a, b ); } );
  for ( std::size_t i = 0; i + 1 < v.size(); ++i ) {
    REQUIRE( NC::cmpNatural( v.at(i), v.at(i+1) ) );
    REQUIRE( !NC::cmpNatural( v.at(i+1), v.at(i) ) );
  }
  for ( int k = 0; k < 20000; ++k ) {
    const auto i = rnd( v.size() ), j = rnd( v.size() );
    REQUIRE( NC::cmpNatural( v.at(i), v.at(j) ) == ( i < j ) );
  }
  std::cout << "cmpNatural: " << v.size() << " distinct random strings"
            << " ordered consistently and as the reference implementation"
            << std::endl;
}

void test_utf8() {
  //All code points in all encoding lengths (i.e. also overlong ones and
  //those beyond Unicode), and with truncations:
  auto encode = []( std::uint32_t cp, int len, char* out ) {
    if ( len == 1 ) {
      out[0] = static_cast<char>( cp );
    } else {
      constexpr unsigned lead[] = { 0, 0, 0xC0, 0xE0, 0xF0 };
      for ( int i = len - 1; i > 0; --i, cp >>= 6 )
        out[i] = static_cast<char>( 0x80 | ( cp & 0x3F ) );
      out[0] = static_cast<char>( lead[len] | cp );
    }
  };
  constexpr std::uint32_t cpend[] = { 0, 0x80, 0x800, 0x10000, 0x200000 };
  constexpr std::uint32_t dangerous[] = {
    0x061C, 0x200E, 0x200F, 0x2028, 0x2029, 0x202A, 0x202B, 0x202C, 0x202D,
    0x202E, 0x2066, 0x2067, 0x2068, 0x2069 };
  //(4-byte sequences fully up to U+1FFFF and around U+10FFFF and the end of
  //the range, elsewhere with a stride, to keep the test fast):
  auto next = []( int len, std::uint32_t cp ) -> std::uint32_t
  {
    const bool full = ( len < 4 || cp < 0x20000
                        || ( cp >= 0x10F000 && cp < 0x111000 )
                        || cp >= 0x1FF000 );
    return cp + ( full ? 1 : 0xFF1 );
  };
  for ( int len = 1; len <= 4; ++len ) {
    for ( std::uint32_t cp = 0; cp < cpend[len]; cp = next( len, cp ) ) {
      char buf[5] = { 'a', 0, 0, 0, 0 };
      encode( cp, len, buf + 1 );
      bool ok = ( cp >= cpend[len-1] && cp <= 0x10FFFF
                  && !( cp >= 0xD800 && cp <= 0xDFFF )
                  && !( cp < 0x20 || ( cp >= 0x7F && cp < 0xA0 ) )
                  && !( cp >= 0xFDD0 && cp <= 0xFDEF )
                  && ( cp & 0xFFFE ) != 0xFFFE );
      for ( auto d : dangerous )
        ok = ok && cp != d;
      const bool tab = ( len == 1 && cp == '\t' );
      const bool nl = ( len == 1 && ( cp == '\n' || cp == '\r' ) );
      const char* bad = buf + 1;
      const std::size_t n = 1 + len;
      using T = NC::AllowTabs;
      using N = NC::AllowNewLine;
      REQUIRE( NC::findNonSimpleUTF8( buf, n )
               == ( ok || tab || nl ? nullptr : bad ) );
      REQUIRE( NC::findNonSimpleUTF8( buf, n, T::No, N::Yes )
               == ( ok || nl ? nullptr : bad ) );
      REQUIRE( NC::findNonSimpleUTF8( buf, n, T::Yes, N::No )
               == ( ok || tab ? nullptr : bad ) );
      REQUIRE( NC::isSimpleUTF8( buf, n, T::No, N::No ) == ok );
      for ( int k = 1; k < len; ++k )
        REQUIRE( NC::findNonSimpleUTF8( buf, 1 + k ) == bad );
    }
  }
  //Stray continuation and invalid lead bytes, and a bad continuation byte:
  for ( unsigned u = 0x80; u < 0x100; ++u ) {
    if ( u >= 0xC0 && u < 0xF8 )
      continue;
    const char buf[2] = { 'a', static_cast<char>( u ) };
    REQUIRE( NC::findNonSimpleUTF8( buf, 2 ) == buf + 1 );
  }
  const char badcont[] = "ab\xe2\x28\xa1";
  REQUIRE( NC::findNonSimpleUTF8( badcont, 5 ) == badcont + 2 );
  const char ok[] = "a\xc3\xa9\xe2\x82\xac\xf0\x9f\x98\x80\t\n";
  REQUIRE( NC::isSimpleUTF8( ok, sizeof(ok) - 1 ) );
  REQUIRE( NC::isSimpleUTF8( ok, 0 ) );
}

int main(int,char**) {
  //constexpr string helpers and ShortStr::constexpr_make work at compile time:
  static_assert( NC::constexpr_strlen("hello") == 5, "" );
  static_assert( NC::constexpr_strlen("") == 0, "" );
  static_assert( NC::constexpr_cstrequal("ab","ab"), "" );
  static_assert( !NC::constexpr_cstrequal("ab","abc"), "" );
  static_assert( NC::constexpr_strcmp("ab",2,"abc",3) < 0, "" );
  static_assert( NC::constexpr_strcmp("b",1,"a",1) > 0, "" );
  static_assert( NC::constexpr_strcmp("",0,"",0) == 0, "" );
  {
    constexpr auto s = NC::ShortStr<8>::constexpr_make("foo");
    static_assert( s.size() == 3, "" );
    std::cout<<"constexpr ShortStr: \""<<s<<"\""<<std::endl;
  }
  std::cout<<"test_split begin"<<std::endl;
  test_split();
  std::cout<<"test_split end"<<std::endl;
  std::cout<<"test_misc begin"<<std::endl;
  test_misc();
  std::cout<<"test_misc emd"<<std::endl;
  test_str2dblconverter();
  test_cmpnatural();
  test_utf8();
  std::cout<<"all done"<<std::endl;
  return 0;
}
