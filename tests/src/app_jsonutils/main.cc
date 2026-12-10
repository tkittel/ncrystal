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
#include <iostream>
#include <sstream>
#include <cstdio>
namespace NC = NCrystal;

namespace {

  //The original char-by-char implementation of streamJSON(StrView), as a
  //reference for the current one:
  void refStreamJSON( std::ostream& os, NC::StrView sv )
  {
    os << '"';
    for ( auto ch : sv ) {
      switch ( ch ) {
      case '\x00' : os << '"'; return;
      case '"'    : os << "\\\""; continue;
      case '\\'   : os << "\\\\"; continue;
      case '\n'   : os << "\\n"; continue;
      case '\r'   : os << "\\r"; continue;
      case '\t'   : os << "\\t"; continue;
      default:
        if ( ch < '\x20' && ch >= '\x01' ) {
          char buf[8];
          std::snprintf(buf, sizeof(buf)-1, "%04x", (unsigned char)(ch));
          os << "\\u"<<buf;
        } else {
          os << ch;
        }
      }
    }
    os << '"';
  }

  std::string jsonStr( const std::string& s )
  {
    std::ostringstream os;
    NC::streamJSON( os, NC::StrView( s ) );
    return os.str();
  }

  std::string refJsonStr( const std::string& s )
  {
    std::ostringstream os;
    refStreamJSON( os, NC::StrView( s ) );
    return os.str();
  }

  void testStringsVsReference()
  {
    //All bytes alone and at the start, middle and end of other text, and all
    //pairs of bytes:
    unsigned ntests = 0;
    auto check = [&ntests]( const std::string& s )
    {
      ++ntests;
      nc_assert_always( jsonStr( s ) == refJsonStr( s ) );
    };
    check( std::string() );
    for ( int i = 0; i < 256; ++i ) {
      const std::string c( 1, static_cast<char>( i ) );
      check( c );
      check( c + "abc" );
      check( "abc" + c );
      check( "ab" + c + "cd" );
      check( "ab" + c + "cd" + c + c + "ef" );
      for ( int j = 0; j < 256; ++j )
        check( c + std::string( 1, static_cast<char>( j ) ) );
    }
    check( std::string( 100000, 'x' ) + "\"" + std::string( 100000, 'y' ) );
    std::cout << "streamJSON(StrView) identical to reference for " << ntests
              << " strings" << std::endl;
    //A few literal results:
    for ( auto s : { std::string(""), std::string("abc"),
                     std::string("a\"b\\c\nd\re\tf"),
                     std::string("\x01\x1f end"),
                     std::string("before\0after",12),
                     std::string("\xc3\x85") } )
      std::cout << "  " << jsonStr( s ) << std::endl;
  }
  void printObject( const char * t) { std::cout << t; }
  void printObject( const std::string& t) { std::cout << t; }
  void printObject( double t) { std::cout << t; }
  void printObject( float t) { std::cout << t; }
  template<class T, typename std::enable_if<std::is_integral<T>::value>::type* = nullptr>
  void printObject( T t ) {  std::cout << t; }

  template<typename TContainer, typename T = typename TContainer::const_iterator>
  void printObject( const TContainer& c)
  {
    std::cout <<"{";
    for ( auto & e : c ) {
      printObject(e);
      std::cout<<",";
    }
    std::cout<<"}";
  }

  template<class TVal>
  void printObject( const NC::EncapsulatedValue<TVal>& t) { std::cout << t; }

  template<class TVal>
  void printObject( const NC::Optional<TVal>& t)
  {
    if ( t.has_value() )
      printObject(t.value());
    else
      printObject("<NO-VALUE>");
  }

  template<class T>
  void test(const T& t )
  {
    std::cout << "Test object: >>>";
    printObject(t);
    std::cout << "<<<\n";
    std::cout << "As JSON: >>>";
    NC::streamJSON( std::cout, t );
    std::cout << "<<<\n";
  }

  template<class T>
  void test_wopt(const T& t )
  {
    test(t);
    NC::Optional<T> to;
    test(to);
    to = t;
    test(to);
  }

  template<class T>
  void checkInt( T v )
  {
    std::ostringstream ref, os;
    ref << v;
    NC::streamJSON( os, v );
    nc_assert_always( os.str() == ref.str() );
  }

  template<class T>
  void checkIntType()
  {
    using L = std::numeric_limits<T>;
    for ( T v : { L::min(), L::max(), T(0), T(1), T(9), T(10), T(99),
                  T(100), static_cast<T>( L::max() / 10 ),
                  static_cast<T>( L::min() / 10 ),
                  static_cast<T>( L::min() + 1 ) } )
      checkInt( v );
    if ( std::is_signed<T>::value )
      for ( T v : { T(-1), T(-9), T(-10), T(-99), T(-100) } )
        checkInt( v );
  }

  void testIntegers()
  {
    checkIntType<short>();
    checkIntType<unsigned short>();
    checkIntType<int>();
    checkIntType<unsigned>();
    checkIntType<long>();
    checkIntType<unsigned long>();
    checkIntType<long long>();
    checkIntType<unsigned long long>();
    checkIntType<std::int64_t>();
    checkIntType<std::uint64_t>();
    checkIntType<std::size_t>();
    for ( std::int64_t v = -100000; v <= 100000; ++v )
      checkInt( v );
    std::cout << "streamJSON(integers) identical to operator<<" << std::endl;
    NC::streamJSON( std::cout, std::numeric_limits<std::int64_t>::min() );
    std::cout << ' ';
    NC::streamJSON( std::cout, std::numeric_limits<std::uint64_t>::max() );
    std::cout << std::endl;
  }
}

int main()
{
  testStringsVsReference();
  testIntegers();
  test("Hello world");
  test("Hello world\\n");
  test_wopt(std::string("Hello worldopt\\n"));
  test("Hello '\"{}\\world\n\tyo\xc3\x85\xc3\xa6\xc3\xb8");
  //                            ^^^^^^^^^^^^^^^^^^^^^^^^
  // The last three unicode chars above (two bytes each) are uppercase danish A
  // with ring lowercase danish ae lowercase danish o-slash

  test_wopt(17.5);
  test(NC::kPi);
  test(-17);
  test(1234567891234567ull);
  test((uint16_t)17);
  test((int16_t)-17);
  test_wopt(-17.5e3f);
  test(NC::VectS{"hello","world\n\tyo\xc3\x85\xc3\xa6\xc3\xb8","bla"});
  test_wopt(NC::VectS{});
  test(NC::VectD{1e-100,std::numeric_limits<double>::infinity()});
  test(NC::VectD{});
  test(std::vector<NC::VectS>{{"hello"},{"a","b","c"},{}});
  test_wopt(NC::NeutronEnergy{1.8});
  test(NC::NeutronDirection{0.5,0.5,0.0});

  using OptDbl = NC::Optional<double>;
  OptDbl vopt = 1234.0;
  test(vopt);
  vopt = 12345;
  //pretty twisted usage, but I guess it is supported...:
  NC::Optional<OptDbl> voptopt;
  test(voptopt);
  voptopt = NC::Optional<double>{};
  test(voptopt);
  voptopt = NC::Optional<double>{5555.0};
  test(voptopt);
  return 0;
}
