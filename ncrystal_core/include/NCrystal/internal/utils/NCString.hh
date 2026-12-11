#ifndef NCrystal_String_hh
#define NCrystal_String_hh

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

//String-related utilities

#include "NCrystal/internal/utils/NCSpan.hh"
#include "NCrystal/core/NCTypes.hh"

namespace NCRYSTAL_NAMESPACE {

  class StrView;

  //All bytes must be in range 32..126 (plus optionally new-lines and tabs).
  enum class AllowTabs { Yes, No };
  enum class AllowNewLine { Yes, No };
  constexpr bool isSimpleASCII(char ch, AllowTabs = AllowTabs::Yes, AllowNewLine = AllowNewLine::Yes) noexcept;
  constexpr bool isSimpleASCII(const char* str_begin, std::size_t len, AllowTabs = AllowTabs::Yes, AllowNewLine = AllowNewLine::Yes) noexcept;
  bool isSimpleASCII(const std::string&, AllowTabs = AllowTabs::Yes, AllowNewLine = AllowNewLine::Yes) noexcept;
  bool isSimpleASCII(const char*, AllowTabs = AllowTabs::Yes, AllowNewLine = AllowNewLine::Yes) noexcept;

  //Like isSimpleASCII, but also accepting non-ASCII characters in valid
  //UTF-8 encoding. Never accepted are control characters (U+0080 to U+009F),
  //noncharacters (U+FDD0 to U+FDEF and the last two code points of each
  //plane), characters changing the text direction (U+061C, U+200E, U+200F,
  //U+202A to U+202E, U+2066 to U+2069) and the line and paragraph separators
  //U+2028 and U+2029. findNonSimpleUTF8 returns the first byte which is not
  //part of an accepted character (nullptr if there is none).
  bool isSimpleUTF8(const char* str_begin, std::size_t len, AllowTabs = AllowTabs::Yes, AllowNewLine = AllowNewLine::Yes) noexcept;
  const char* findNonSimpleUTF8(const char* str_begin, std::size_t len, AllowTabs = AllowTabs::Yes, AllowNewLine = AllowNewLine::Yes) noexcept;

  //Strip excess whitespace (" \t\r\n") from both ends of string:
  void trim( std::string& );
  std::string trim2( std::string );
  VectS trimEntries( VectS&& );//trim all entries

  //Check for whitespace (" \t\r\n"):
  constexpr bool isWhiteSpace( const char ) noexcept;

  //Split input string on separator (default sep=0 means splitting on general
  //whitespace - " \t\r\n"). Empty parts are only kept when sep!=0 (similar to
  //pythons str.split()). Finally, maxsplit can be used to limit the number of
  //splittings performed:
  VectS split2( const std::string& input,
                std::size_t maxsplit = 0,
                char sep = 0);

  //Backwards compatible version. Results are placed in output vector, which is
  //first cleared of existing contents. Eventually we will remove this version
  //and rename split2->split:
  void split(VectS& output,
             const std::string& input,
             std::size_t maxsplit = 0,
             char sep = 0 );

  //Substrings at edges:
  bool startswith(const std::string& str, const std::string& substr);
  bool endswith(const std::string& str, const std::string& substr);
  bool startswith(const std::string& str, char );
  bool endswith(const std::string& str, char );

  //Check if given char or substring (needle) is present in a string (haystack):
  bool contains(const std::string& haystack, char needle );
  bool contains(const std::string& haystack, const std::string& needle);
  //Check if any of the chars in "needles" is present in the string (haystack):
  bool contains_any(const std::string& haystack, const std::string& needles);
  //Check if "haystack" consists entirely of chars from string needles:
  bool contains_only(const std::string& haystack, const std::string& needles);

  //Change string casing:
  std::string lowerCase( std::string );
  std::string upperCase( std::string );

  //String justification:
  std::string str_rjust( std::string, std::size_t n );
  std::string str_ljust( std::string, std::size_t n );

  //Check if letter (defined as containing only a-zA-Z):
  constexpr bool isAlpha( const char ) noexcept;

  //Check if alphanumeric (defined as containing only a-zA-Z0-9):
  constexpr bool isAlphaNumeric( const char ) noexcept;
  bool isAlphaNumeric( const std::string& ) noexcept;

  //Convert strings to numbers. In case of problems, a BadInput exception will
  //be thrown (provide err to modify the message in that exception):
  NCRYSTAL_API double str2dbl( StrView, const char * errmsg = 0);//marked NCRYSTAL_API since used in custom physics example
  int str2int( StrView, const char * errmsg = 0);
  std::int32_t str2int32( StrView, const char * errmsg = 0);
  std::int64_t str2int64( StrView, const char * errmsg = 0);
  std::uint64_t str2uint64( StrView, const char * errmsg = 0);

  //Same results as str2dbl and safe_str2dbl, but faster when converting many
  //numbers (e.g. when parsing data files), since it reuses one stream instead
  //of creating and imbuing a new one for each number:
  class Str2DblConverter final : private MoveOnly {
  public:
    Str2DblConverter();
    ~Str2DblConverter();
    Str2DblConverter( Str2DblConverter&& ) noexcept;
    Str2DblConverter& operator=( Str2DblConverter&& ) noexcept;
    double convert( StrView, const char * errmsg = 0 );
    Optional<double> tryConvert( StrView );
  private:
    struct Impl;
    Pimpl<Impl> m_impl;
  };

  //Versions which don't throw:
  bool safe_str2dbl( StrView, double& result );
  bool safe_str2int( StrView, std::int32_t& result );
  bool safe_str2int( StrView, std::int64_t& result );
  bool safe_str2uint( StrView, std::uint64_t& result );

  //How many digits does string end with (e.g. 1 in "H1", 0 in "H1a", 3 in "Bla123".
  unsigned countTrailingDigits( const std::string& ss );

  //"Bla123" => ("Bla","123"). Special cases: "Bla" -> ("Bla","") "Bla012" -> ("Bla","012")
  PairSS decomposeStrWithTrailingDigits( const std::string& ss );

  //Format a value like 10000 as "1e4", 1200 as "12e3", 120000 as "12e4" but
  //anything not divisible by 10^k for k>=3 as just the plain integer value.
  std::string fmtUInt64AsNiceDbl( std::uint64_t );

  //Replace all occurances of oldtxt in str with newtxt:
  void strreplace(std::string& str, const std::string& oldtxt, const std::string& newtxt);

  //cmp for natural sorting ("X2" before "X10"), ties ("X02" vs "X2") broken
  //by normal string cmp:
  bool cmpNatural( StrView a, StrView b );

  //Join ["a","bb","123"] -> "a bb 123":
  std::string joinstr(const VectS& parts );//join by single space
  std::string joinstr(const Span<const StrView>& parts );//join by single space
  std::string joinstr(const Span<const StrView>& parts, StrView sep );
  std::string joinstr(const VectS& parts, StrView sep );

  //Convert values to/from hex strings:
  std::string bytes2hexstr(const std::vector<uint8_t>& v);
  std::vector<uint8_t> hexstr2bytes(const std::string& v);

  //Common access to environment variables - will usually be prefixed with
  //NCRYSTAL_ (expand with ncgetenv_varname below). Unset variables means that
  //the default values will be returned. The _dbl/_int versions throws BadInput
  //exceptions in case of problems:
  //
  //NB: In the absence of calls to setenv/putenv/unsetenv, concurrent calls to
  //these functions are safe (since C++11).
  std::string ncgetenv(std::string, std::string defval = std::string() );
  double ncgetenv_dbl(std::string, double defval = 0.0);
  int ncgetenv_int(std::string, int defval = 0 );
  std::int64_t ncgetenv_int64(std::string, std::int64_t defval = 0 );
  bool ncgetenv_bool(std::string);//if set to 1 -> true, 0/unset -> false (otherwise exception).
  //Exanded name of the environment variable accessed by the above functions
  //(use for instance to print variable names in error messages):
  std::string ncgetenv_varname(std::string);

  //Find forbidden characters. Either from a given list and/or by looking for non-ASCII characters.
  //If any are found, return a string representation suitable for printing in error messages.
  enum class ExtraForbidOpt{ RequireSimpleASCII, None };
  Optional<std::string> findForbiddenChar( const StrView& teststr,
                                           const StrView& forbidden_chars,
                                           ExtraForbidOpt extra = ExtraForbidOpt::None );
  //Display char like:>>"a"<<, >>"$"<<, >>"\""<<, >>"\x09"<<, ...
  std::string displayCharSafeQuoted( char ch, char quote_char = '"' );

  ///////////////////////////////////////////////////////
  // A few utilities only intended for constexpr
  // code (inefficient for runtime usage):

  constexpr std::size_t constexpr_strlen( const char* ) noexcept;
  constexpr bool constexpr_cstrequal( const char * c1, const char * c2 ) noexcept;

  //Non-null terminated string:
  constexpr std::int64_t
  constexpr_strcmp( const char* c1, std::size_t l1,
                    const char* c2, std::size_t l2 ) noexcept;

  ///////////////////////////////////////////////////////
  // JSON encoding data:

  //Strings (ascii or utf-8) as properly escaped JSON strings:
  void streamJSON( std::ostream&, StrView );
  void streamJSON( std::ostream&, const char * );
  void streamJSON( std::ostream&, const std::string& );

  //Floating point as JSON numbers (always keeping double precision and FP-type
  //identity, e.g. "5.0" not "5"):
  void streamJSON( std::ostream&, float );
  void streamJSON( std::ostream&, double );

  //Integers as JSON integer numbers (but forbid 8-bit ints and chars to avoid type ambiguity):
  template<class T, typename std::enable_if<std::is_integral<T>::value>::type* = nullptr>
  void streamJSON( std::ostream&, T );
  void streamJSON( std::ostream&, char ) = delete;
  void streamJSON( std::ostream&, uint8_t ) = delete;
  void streamJSON( std::ostream&, int8_t ) = delete;

  //Bools become true / false in json:
  void streamJSON( std::ostream&, bool );

  //Use the json_null_t type to write out JSON null:
  struct json_null_t{};
  void streamJSON( std::ostream&, json_null_t );

  //De-encapsulate values automatically:
  template<class TVal>
  void streamJSON( std::ostream&, const EncapsulatedValue<TVal>& );

  //Optional values (becomes JSON null in case of no value):
  template<class TVal>
  void streamJSON( std::ostream&, const Optional<TVal>& );

  //Containers becomes JSON arrays:
  template<class TContainer,
           typename T = typename TContainer::const_iterator>
  void streamJSON( std::ostream&, const TContainer& );
  template<class T1, class T2>
  void streamJSON( std::ostream&, const std::pair<T1,T2>& );

  //Like streamJSON(double), but faster: always 17 significant digits (still
  //exact and always decoded as a floating point number), so "0.1" becomes
  //"0.10000000000000001". Output is independent of the locale:
  void streamJSONFastNotPretty( std::ostream&, double );

  //For very long arrays of double data:
  void streamJSONHugeDblVect( std::ostream&, VectD&& );
  void setJSONHugeArrayState( std::ostream&, bool enable = true );
  void transferJSONHugeArrayState( std::ostream& from, std::ostream& to );

  //Input arrays for JSON queries: registerJSONInputDblVect stores the data and
  //returns a placeholder "__ncrystal__dblinarray::<key>::<size>" for use as a
  //query entry. Query implementations retrieve the data (once only) with
  //takeJSONInputDblVect, which throws BadInput for invalid or already taken
  //placeholders. isJSONInputDblVect only checks the placeholder syntax, and
  //discardJSONInputDblVect removes any data (no-op if already taken).
  std::string registerJSONInputDblVect( VectD&& );
  VectD takeJSONInputDblVect( StrView placeholder );
  bool isJSONInputDblVect( StrView );
  void discardJSONInputDblVect( StrView placeholder );

  //The same for (large) input texts, with placeholders
  //"__ncrystal__txtinput::<key>::<size>":
  std::string registerJSONInputText( std::string&& );
  std::string takeJSONInputText( StrView placeholder );
  bool isJSONInputText( StrView );
  void discardJSONInputText( StrView placeholder );

  //Entries in dictionary "\"key\":<value>":
  enum class JSONDictPos { FIRST, LAST, OTHER };
  template<class T>
  inline void streamJSONDictEntry( std::ostream&,
                                   const char * key,
                                   const T& value,
                                   JSONDictPos pos = JSONDictPos::OTHER);
}

#include "NCrystal/internal/utils/NCStrView.hh"

////////////////////////////
// Inline implementations //
////////////////////////////

namespace NCRYSTAL_NAMESPACE {

  inline constexpr std::size_t constexpr_strlen( const char* cstr ) noexcept {
    std::size_t n = 0;
    while ( cstr[n] )
      ++n;
    return n;
  }

  inline constexpr bool constexpr_cstrequal( const char * c1, const char * c2 ) noexcept {
    for ( ; *c1 == *c2; ++c1, ++c2 )
      if ( !*c1 )
        return true;
    return false;
  }

  inline constexpr std::int64_t constexpr_strcmp( const char* c1, std::size_t l1, const char* c2, std::size_t l2 ) noexcept
  {
    for ( ; l1 && l2; ++c1, ++c2, --l1, --l2 )
      if ( *c1 != *c2 )
        return *c1 - *c2;
    return l1 ? 1 : ( l2 ? -1 : 0 );
  }

  inline const char* findNonSimpleUTF8( const char* p, std::size_t len,
                                        AllowTabs allow_tab,
                                        AllowNewLine allow_newline ) noexcept
  {
    //FIXME: NCMAT comments and file names in cfg-strings should possibly be
    //checked with this function.
    const char* const e = p + len;
    while ( p < e ) {
      const unsigned u = static_cast<unsigned char>( *p );
      if ( u < 0x80 ) {
        if ( !isSimpleASCII( *p, allow_tab, allow_newline ) )
          return p;
        ++p;
        continue;
      }
      //Number of continuation bytes, bits of the first byte, and lowest code
      //point which needs this many bytes:
      int n;
      std::uint32_t cp, cpmin;
      if ( ( u & 0xE0 ) == 0xC0 ) {
        n = 1; cp = u & 0x1F; cpmin = 0x80;
      } else if ( ( u & 0xF0 ) == 0xE0 ) {
        n = 2; cp = u & 0x0F; cpmin = 0x800;
      } else if ( ( u & 0xF8 ) == 0xF0 ) {
        n = 3; cp = u & 0x07; cpmin = 0x10000;
      } else {
        return p;
      }
      if ( e - p <= n )
        return p;
      for ( int i = 1; i <= n; ++i ) {
        const unsigned c = static_cast<unsigned char>( p[i] );
        if ( ( c & 0xC0 ) != 0x80 )
          return p;
        cp = ( cp << 6 ) | ( c & 0x3F );
      }
      //Overlong encodings, beyond Unicode, surrogates, control characters
      //and noncharacters:
      if ( cp < cpmin || cp > 0x10FFFF || ( cp >= 0xD800 && cp <= 0xDFFF )
           || cp < 0xA0 || ( cp >= 0xFDD0 && cp <= 0xFDEF )
           || ( cp & 0xFFFE ) == 0xFFFE )
        return p;
      //Direction changes, and line and paragraph separators:
      if ( cp == 0x061C || ( cp >= 0x200E && cp <= 0x200F )
           || ( cp >= 0x2028 && cp <= 0x202E )
           || ( cp >= 0x2066 && cp <= 0x2069 ) )
        return p;
      p += n + 1;
    }
    return nullptr;
  }

  inline bool isSimpleUTF8( const char* str_begin, std::size_t len,
                            AllowTabs allow_tab,
                            AllowNewLine allow_newline ) noexcept
  {
    return !findNonSimpleUTF8( str_begin, len, allow_tab, allow_newline );
  }

  inline bool isSimpleASCII(const char * cstr, AllowTabs allow_tab, AllowNewLine allow_newline) noexcept
  {
    for ( auto c = cstr; *c; ++c ) {
      if ( !isSimpleASCII(*c, allow_tab, allow_newline) )
        return false;
    }
    return true;
  }

  inline constexpr bool isSimpleASCII(const char* str_begin, std::size_t len, AllowTabs allow_tab, AllowNewLine allow_newline) noexcept
  {
    auto c = str_begin;
    auto cE = c+len;
    for ( ; c != cE; ++c )
      if ( !isSimpleASCII(*c,allow_tab,allow_newline) )
        return false;
    return true;
  }

  inline constexpr bool isSimpleASCII(char ch, AllowTabs allow_tab, AllowNewLine allow_newline) noexcept
  {
    //If not in 32..126, it must be a control char or char with high bit set
    //(e.g. extended ascii or utf-8 multibyte char). Of these, we only
    //(optionally) allow select whitespace.
    static_assert('\t'<32&&'\n'<32&&'\r'<32,"");
    return ( ch > '\x1f' && ch < '\x7f' )//0x1f=31, 0x7f=127
      || ((allow_tab==AllowTabs::Yes)&&ch=='\t')
      || ((allow_newline==AllowNewLine::Yes)&&(ch=='\n'||ch=='\r'));
  }

  inline bool isSimpleASCII(const std::string& s, AllowTabs allow_tab, AllowNewLine allow_newline) noexcept
  {
    auto c = s.c_str();
    auto cE = c + s.size();
    for ( ; c != cE; ++c )
      if ( !isSimpleASCII(*c,allow_tab,allow_newline) )
        return false;
    return true;
  }

  inline constexpr bool isWhiteSpace(const char c) noexcept
  {
    return c <= ' ' && c >= '\t' && ( c==' ' || c=='\n' || c=='\t' || c=='\r' );
  }

  inline bool contains(const std::string& haystack, char needle )
  {
    return haystack.find(needle) != std::string::npos;
  }

  inline bool contains(const std::string& haystack, const std::string& needle)
  {
    return haystack.find(needle) != std::string::npos;
  }

  inline std::string trim2( std::string s )
  {
    trim(s);
    return s;
  }

  inline std::string lowerCase( std::string s )
  {
    static_assert('A'+32 == 'a',"");
    for (auto& c : s)
      if ( c >= 'A' && c <= 'Z' )
        c += 32;
    return s;
  }

  inline std::string upperCase( std::string s )
  {
    static_assert('A'+32 == 'a',"");
    for (auto& c : s)
      if ( c >= 'a' && c <= 'z' )
        c -= 32;
    return s;
  }

  inline constexpr bool isAlpha( const char c ) noexcept
  {
    return ( c>='a' && c<='z' ) || ( c>='A' && c<='Z' );
  }

  inline constexpr bool isAlphaNumeric( const char c ) noexcept
  {
    return ( c>='a' && c<='z' ) || ( c>='A' && c<='Z' ) || ( c>='0' && c<='9' );
  }

  inline bool isAlphaNumeric( const std::string& s ) noexcept
  {
    for ( auto c : s )
      if (!isAlphaNumeric(c))
        return false;
    return true;
  }

  inline bool startswith(const std::string& str, char c ) { return !str.empty() && str.front()==c; }
  inline bool endswith(const std::string& str, char c ) { return !str.empty() && str.back()==c; }

  inline std::string str_rjust( std::string str, std::size_t n )
  {
    const auto ssize = str.size();
    if ( ssize >= n )
      return str;
    std::string res( n - ssize, ' ' );
    res += str;
    return res;
  }

  inline std::string str_ljust( std::string str, std::size_t n )
  {
    const auto ssize = str.size();
    if ( ssize <= n )
      str.append( n - ssize, ' ' );
    return str;
  }

  inline VectS trimEntries( VectS&& v )
  {
    VectS vv(std::move(v));
    for ( auto& e : vv )
      trim(e);
    return vv;
  }

  inline void streamJSON( std::ostream& os, json_null_t ) { os << "null"; }
  inline void streamJSON( std::ostream& os, bool b ) { os << ( b ? "true" : "false" ); }
  inline void streamJSON( std::ostream& os, const std::string&  s) { streamJSON(os,s.c_str()); }
  inline void streamJSON( std::ostream& os, const char * cstr ) { streamJSON(os,StrView(cstr)); }
  inline void streamJSON( std::ostream& os, float v ) { streamJSON(os,double(v)); }
  namespace detail {
    template<class T>
    constexpr bool isNegativeInt( T v, std::true_type ) { return v < 0; }
    template<class T>
    constexpr bool isNegativeInt( T, std::false_type ) { return false; }
  }

  template<class T, typename std::enable_if<std::is_integral<T>::value>::type*>
  inline void streamJSON( std::ostream& os, T val )
  {
    //Digits written backwards into a buffer and streamed with one os.write
    //(much faster than os << val):
    using UT = typename std::make_unsigned<T>::type;
    const bool neg = detail::isNegativeInt( val, std::is_signed<T>() );
    UT u = static_cast<UT>( val );
    if ( neg )
      u = static_cast<UT>( UT(0) - u );
    char buf[24];
    char * const bufend = buf + sizeof(buf);
    char * p = bufend;
    do {
      *--p = static_cast<char>( '0' + static_cast<int>( u % 10u ) );
      u = static_cast<UT>( u / 10u );
    } while ( u );
    if ( neg )
      *--p = '-';
    os.write( p, static_cast<std::streamsize>( bufend - p ) );
  }
  template<class T1, class T2>
  inline void streamJSON( std::ostream& os, const std::pair<T1,T2>& val )
  {
    os << '[';
    streamJSON(os,val.first);
    os << ',';
    streamJSON(os,val.second);
    os << ']';
  }

  template<class TVal>
  inline void streamJSON( std::ostream& os, const EncapsulatedValue<TVal>& v )
  {
    streamJSON(os,v.get());
  }

  template<class TVal>
  inline void streamJSON( std::ostream& os, const Optional<TVal>& v )
  {
    if ( v.has_value() )
      streamJSON(os, v.value() );
    else
      streamJSON(os, json_null_t{} );
  }

  template<class TContainer, typename T>
  inline void streamJSON( std::ostream& os, const TContainer& arr )
  {
    os << '[';
    bool first(true);
    using std::begin;
    using std::end;
    auto it = begin(arr);
    auto itE = end(arr);
    for (;it!=itE;++it) {
      if ( first ) {
        first = false;
      } else {
        os << ',';
      }
      streamJSON(os,*it);
    }
    os << ']';
  }

  template<class T>
  inline void streamJSONDictEntry( std::ostream& os,
                                   const char * key ,
                                   const T& value,
                                   JSONDictPos pos)
  {
    os << (pos == JSONDictPos::FIRST?'{':',');
    streamJSON(os,key);
    os <<':';
    streamJSON(os,value);
    if (pos == JSONDictPos::LAST)
      os <<'}';
  }

  inline std::string joinstr(const VectS& parts )
  {
    return joinstr(parts,StrView::make(" "));
  }

  inline std::string joinstr(const Span<const StrView>& parts )
  {
    return joinstr(parts,StrView::make(" "));
  }

  inline std::string joinstr(const VectS& parts, StrView sep )
  {
    SmallVector<StrView,8> v;
    for ( auto& e : parts )
      v.emplace_back( e );
    return joinstr( Span<const StrView>(v), sep );
  }

}

#endif
