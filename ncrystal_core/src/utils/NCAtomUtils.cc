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

#include "NCrystal/internal/utils/NCAtomUtils.hh"
#include "NCrystal/internal/utils/NCString.hh"
#include "NCrystal/internal/utils/NCMath.hh"
namespace NC = NCrystal;
namespace NCAU = NCrystal::AtomUtils;

namespace NCRYSTAL_NAMESPACE {
  namespace AtomUtils {
    namespace {
      static const std::string s_natelemlist[] = { "H"_s, "He"_s, "Li"_s, "Be"_s, "B"_s, "C"_s,
        "N"_s, "O"_s, "F"_s, "Ne"_s, "Na"_s, "Mg"_s, "Al"_s, "Si"_s, "P"_s, "S"_s, "Cl"_s,
        "Ar"_s, "K"_s, "Ca"_s, "Sc"_s, "Ti"_s, "V"_s, "Cr"_s, "Mn"_s, "Fe"_s, "Co"_s,
        "Ni"_s, "Cu"_s, "Zn"_s, "Ga"_s, "Ge"_s, "As"_s, "Se"_s, "Br"_s, "Kr"_s, "Rb"_s,
        "Sr"_s, "Y"_s, "Zr"_s, "Nb"_s, "Mo"_s, "Tc"_s, "Ru"_s, "Rh"_s, "Pd"_s, "Ag"_s,
        "Cd"_s, "In"_s, "Sn"_s, "Sb"_s, "Te"_s, "I"_s, "Xe"_s, "Cs"_s, "Ba"_s, "La"_s,
        "Ce"_s, "Pr"_s, "Nd"_s, "Pm"_s, "Sm"_s, "Eu"_s, "Gd"_s, "Tb"_s, "Dy"_s, "Ho"_s,
        "Er"_s, "Tm"_s, "Yb"_s, "Lu"_s, "Hf"_s, "Ta"_s, "W"_s, "Re"_s, "Os"_s, "Ir"_s,
        "Pt"_s, "Au"_s, "Hg"_s, "Tl"_s, "Pb"_s, "Bi"_s, "Po"_s, "At"_s, "Rn"_s, "Fr"_s,
        "Ra"_s, "Ac"_s, "Th"_s, "Pa"_s, "U"_s, "Np"_s, "Pu"_s, "Am"_s, "Cm"_s, "Bk"_s,
        "Cf"_s, "Es"_s, "Fm"_s, "Md"_s, "No"_s, "Lr"_s, "Rf"_s, "Db"_s, "Sg"_s, "Bh"_s,
        "Hs"_s, "Mt"_s, "Ds"_s, "Rg"_s, "Cn"_s, "Nh"_s, "Fl"_s, "Mc"_s, "Lv"_s, "Ts"_s,
        "Og"_s };
      static const std::map<std::string,unsigned> s_natelem_name2z_map = []()
      {
        std::map<std::string,unsigned> mm;
        constexpr unsigned zmax = (sizeof(s_natelemlist)/sizeof(s_natelemlist[0]));
        for (unsigned zm1 = 0; zm1<zmax; ++zm1)
          mm[s_natelemlist[zm1]] = zm1+1;
        return mm;
      }();

    }
  }
}

const std::string& NCAU::elementZToName(unsigned z)
{
  constexpr unsigned zmax = (sizeof(s_natelemlist)/sizeof(s_natelemlist[0]));
  if ( z < 1 || z > zmax ) {
    static std::string str_empty;
    return str_empty;
  }
  return s_natelemlist[z-1];
}

unsigned NCAU::elementNameToZ(const std::string& name) {
  auto it = s_natelem_name2z_map.find(name);
  return ( it == s_natelem_name2z_map.end() ? 0 : it->second );
}

void NCAU::AtomSymbol::longInit(const std::string& symbol)
{
  //NB: Keep in synch with describeError above.
  nc_assert(m_z==0&&m_a==0);
  std::string tmp = symbol;
  trim(tmp);
  std::string lbl;
  std::string digits;
  std::tie(lbl,digits) = decomposeStrWithTrailingDigits( tmp );
  if ( digits.empty() ) {
    //Special cases first:
    if (lbl=="D") {
      m_z = 1;
      m_a = 2;
    } else if (lbl=="T") {
      m_z = 1;
      m_a = 3;
    } else if (lbl=="X") {
      m_a = 1;
    } else {
      m_z = elementNameToZ(lbl);
      //if m_z is 0, we are invalid, otherwise an element
    }
    return;
  }

  if ( digits.at(0) == '0' ) {
    //Error: Trailing digit can not start with 0!
    return;
  }
  if (lbl=="X") {
    //more than 4 digits means X10000+ which is not allowed:
    if (digits.size()>4)
      return;//Error
    m_a = static_cast<unsigned>(str2int(digits))+1;
    return;
  }
  unsigned digitval = static_cast<unsigned>(digits.size()>3 ? 9999 : str2int(digits));
  if (digitval>300) {
    //Error: Trailing digit too high
    return;
  }
  nc_assert(digitval>0);
  m_z = elementNameToZ(lbl);
  if (m_z) {
    if ( digitval < m_z ) {
      m_z = 0;//Error: invalid isotope (has A < Z)
    } else {
      m_a = digitval;//isotope!
    }
    return;
  } else {
    //Error: Element not recognised (perhaps custom error for lbl=T/D?)
    return;
  }
}

namespace NCRYSTAL_NAMESPACE {
  namespace AtomUtils {
    namespace {
      static const std::string s_lowerabc = "abcdefghijklmnopqrstuvwxyz";
      static const std::string s_upperabc = "ABCDEFGHIJKLMNOPQRSTUVWXYZ";
    }
  }
}

void NCAU::validateAtomDBLine(const VectS& words, unsigned ncmat_version )
{
  nc_assert(ncmat_version>=3);//all NCMAT versions >= v3 have the same ATOMDB
                              //format, apart from the changes in v8: custom
                              //markers beyond X99, and "constant" instead of
                              //"nodefaults"

  auto isDblWithUnit = [](const std::string& s, const std::string& unit, double& val) -> bool
  {
    if (!endswith(s,unit))
      return false;
    auto ss = s.substr(0,s.size()-unit.size());
    return safe_str2dbl(ss,val) && std::isfinite(val);//never NaN or infinity
  };

  if (words.size()>10000)//not documented in ncmat_doc.md, but is really just a sanity check.
    NCRYSTAL_THROW(BadInput,"Invalid specification. Too many words in line!");

  const unsigned nwords = static_cast<unsigned>(words.size());

  static const std::string allowed_special_chars="+-."_s;
  static const std::string allowed_chars = s_upperabc+s_lowerabc+"0123456789+-%*"_s+allowed_special_chars;
  for ( const auto& w : words ) {
    if (w.empty())
      NCRYSTAL_THROW(BadInput,"Invalid specification (empty part)");
    if (!isSimpleASCII(w,AllowTabs::No,AllowNewLine::No))
      NCRYSTAL_THROW2(BadInput,"Invalid specification (must only contain simple ascii characters) :\""<<w<<"\")");
    if (!contains_only(w,allowed_chars))
      NCRYSTAL_THROW2(BadInput,"Invalid specification (must only contain a-zA-Z0-9 and "<<allowed_special_chars<<") :\""<<w<<"\"");
  }

  if (nwords==1&&words.front()=="nodefaults") {
    if ( ncmat_version >= 8 )
      NCRYSTAL_THROW(BadInput,"the \"nodefaults\" keyword is not allowed in"
                     " NCMAT v8 or later");
    return;//ok (if first line)
  }

  auto joinedline = [&words](){ return joinstr(words); };

  auto throwGeneralError = [&joinedline]() { NCRYSTAL_THROW2(BadInput,"Invalid specification. Line"
                                                             " has unsupported format: \""<<joinedline()<<"\""); };

  const bool mode_constant = nwords <= 2 && words.back() == "constant";
  if ( mode_constant && ncmat_version < 8 )
    NCRYSTAL_THROW(BadInput,"the \"constant\" keyword is only allowed in"
                   " NCMAT v8 or later");
  if ( mode_constant && nwords == 1 )
    return;

  bool mode_is = (nwords==3||(nwords>=4&&nwords%2==0)) && words.at(1) == "is";
  double val_mass,val_csl, val_ixs,val_axs;
  bool mode_dataentry = ( nwords==5
                          && isDblWithUnit(words.at(1),"u"_s,val_mass)
                          && isDblWithUnit(words.at(2),"fm"_s,val_csl)
                          && isDblWithUnit(words.at(3),"b"_s,val_ixs)
                          && isDblWithUnit(words.at(4),"b"_s,val_axs) );
  if ( mode_dataentry ) {
    if ( ! (val_mass>0.0 && val_mass < 10000.0 ) )
      NCRYSTAL_THROW2(BadInput,"Invalid specification (mass value out of range in \""<<joinedline()<<"\")");
    if ( ! (val_csl>-1e7 && val_csl < 1e7 ) )
      NCRYSTAL_THROW2(BadInput,"Invalid specification (coherent scattering length out of range in \""<<joinedline()<<"\")");
    if ( ! (val_ixs>=0.0 && val_ixs < 1e7 ) )
      NCRYSTAL_THROW2(BadInput,"Invalid specification (incoherent cross section out of range in \""<<joinedline()<<"\")");
    if ( ! (val_axs>=0.0 && val_axs < 1e7 ) )
      NCRYSTAL_THROW2(BadInput,"Invalid specification (absorption cross section out of range in \""<<joinedline()<<"\")");
  }

  nc_assert(! (mode_is && mode_dataentry) );
  if ( !mode_is && !mode_dataentry && !mode_constant )
    throwGeneralError();

  //Check label at first position:
  std::string label = words.at(0);
  AtomSymbol atomsymbol(label);
  const char * markers = ( ncmat_version < 8
                           ? ( "X, X1, X2, ..., X99 (or up to X9999 starting"
                               " with NCMAT v8)" )
                           : "X, X1, X2, ..., X9999" );
  auto invalidLabelError = [markers](const std::string&lbl)
  {
    NCRYSTAL_THROW2(BadInput,"Invalid specification. The label \""<<lbl
                    <<"\" is neither a standard element name (e.g. Al, H),"
                    " an isotope (e.g. Li6), or a custom marker ("<<markers
                    <<").");
  };
  //custom markers with size()>3 means X100+ which needs v8:
  auto checkLabel = [&invalidLabelError,ncmat_version](const std::string& lbl)
  {
    AtomSymbol as(lbl);
    if ( as.isInvalid() || ( ncmat_version < 8 && as.isCustomMarker()
                             && lbl.size() > 3 ) )
      invalidLabelError(lbl);
  };
  checkLabel(label);
  if ( mode_constant )
    return;

  //Data entry lines:
  if ( mode_dataentry ) {
    if (atomsymbol.isCustomMarker() ) {
      NCRYSTAL_THROW2(BadInput,"Invalid specification (label \""<<label
                      <<"\" is a custom marker, but those are not allowed in data entry lines)");
    }
    return;
  }
  nc_assert(mode_is);
  if ( atomsymbol.isIsotope() ) {
    NCRYSTAL_THROW2(BadInput,"Invalid AtomDB specification (isotope labels like \""
                    <<label<<"\" are not allowed as alias or name of mixtures)");
  }
  if ( nwords==3 ) {
    //Lines like "X is Al"
    checkLabel( words.at(2) );
  } else {
    //Lines like "X is 0.9 Al 0.1 Cr"
    nc_assert(nwords%2==0&&nwords>=4);
    unsigned ncomp = (nwords-2)/2;
    StableSum totfrac;
    for ( unsigned icomp = 0; icomp < ncomp; ++icomp ) {
      //Fraction:
      double frac;
      if ( !safe_str2dbl(words.at(2+icomp*2),frac) || !std::isfinite(frac)
           || frac<=0.0 || !(frac<=1.0) )
        NCRYSTAL_THROW2(BadInput,"Invalid specification (invalid fraction: \""<<words.at(2+icomp*2)<<"\" )");
      totfrac.add(frac);
      checkLabel( words.at(3+icomp*2) );
    }
    if ( ncabs(1.0-totfrac.sum())>1e-10 )//1e-10 here, 1e-9 in NCAtomDBExtender (which should be slightly more relaxed).
      NCRYSTAL_THROW2(BadInput,"Invalid specification (fractions do not add up to 1: \""<<joinedline()<<"\" )");
  }
}

NC::Optional<NCAU::ChemFormTerms> NCAU::tryDecodeChemicalFormula( StrView s )
{
  VectD rounding;
  return tryDecodeChemicalFormula( s, rounding );
}

NC::Optional<NCAU::ChemFormTerms>
NCAU::tryDecodeChemicalFormula( StrView s, VectD& rounding )
{
  auto isDigit = [](char c) { return c>='0'&&c<='9'; };
  ChemFormTerms res;
  rounding.clear();
  std::size_t i = 0;
  auto skipWhiteSpace = [&s,&i]() {
    while ( i < s.size() && isWhiteSpace( s[i] ) )
      ++i;
  };
  skipWhiteSpace();
  while ( i < s.size() ) {
    //Symbol: an upper case letter and all immediately following lower case
    //letters:
    if ( !contains( s_upperabc, s[i] ) )
      return NullOpt;
    std::size_t iE = i + 1;
    while ( iE < s.size() && contains( s_lowerabc, s[iE] ) )
      ++iE;
    AtomSymbol symbol( s.substr( i, iE - i ).to_string() );
    if ( !symbol.isElement() && !symbol.isIsotope() )
      return NullOpt;
    i = iE;
    skipWhiteSpace();
    //Optional count (implicitly 1), digits with at most one decimal point:
    double count = 1.0;
    double rerr = 0.0;
    if ( i < s.size() && !contains( s_upperabc, s[i] ) ) {
      std::size_t jE = i;
      unsigned ndigits = 0, npoints = 0, ndecimals = 0;
      while ( jE < s.size() && ( isDigit( s[jE] ) || s[jE] == '.' ) ) {
        ( s[jE] == '.' ? npoints : ndigits ) += 1;
        if ( npoints && s[jE] != '.' )
          ++ndecimals;
        ++jE;
      }
      if ( !ndigits || npoints > 1
           || !safe_str2dbl( s.substr( i, jE - i ), count )
           || !( count > 0.0 ) || !std::isfinite( count ) )
        return NullOpt;
      if ( npoints ) {
        rerr = 0.5;
        for ( unsigned k = 0; k < ndecimals; ++k )
          rerr /= 10.0;
      }
      i = jE;
      skipWhiteSpace();
    }
    res.emplace_back( count, symbol );
    rounding.push_back( rerr );
  }
  if ( res.empty() )
    return NullOpt;
  return res;
}

NC::Optional<NCAU::DecodedChemForm>
NCAU::tryDecodeSimpleChemicalFormula( std::string s )
{
  //Only elements with positive integral counts written as pure digits:
  if ( contains( s, '.' ) )
    return NullOpt;
  auto terms = tryDecodeChemicalFormula( s );
  if ( !terms.has_value() )
    return NullOpt;
  DecodedChemForm cf;
  for ( auto& e : terms.value() ) {
    if ( !e.second.isElement() || !( e.first <= 1e9 ) )
      return NullOpt;
    cf.emplace_back( static_cast<std::uint_least32_t>( e.first ), e.second );
  }
  if ( cf.size() == 1 )
    return cf;
  return normaliseSimpleChemicalFormula( cf );
}

NCAU::DecodedChemForm NCAU::decodeSimpleChemicalFormula( std::string s ) {
  auto cf = tryDecodeSimpleChemicalFormula(s);
  if (!cf.has_value())
    NCRYSTAL_THROW2(BadInput,"Invalid chemical formula: "<<s);
  return std::move(cf.value());
}

void NCAU::streamSimpleChemicalFormula( std::ostream& os,
                                        const DecodedChemForm& cf )
{
  nc_assert( !cf.empty() );
  for ( auto& e : cf ) {
    nc_assert(e.second.isElement());
    os << elementZToName(e.second.Z());
    if ( e.first != 1 )
      os << e.first;
  }
}

namespace NCRYSTAL_NAMESPACE {
  namespace AtomUtils {
    namespace {
      bool isNearInt( double v )
      {
        return ncabs( std::trunc( v ) - v ) < 1e-15;
      }

      //Fraction p/q (q up to 100) within 1e-15 of x, with the smallest q:
      Optional<std::pair<std::int64_t,std::int64_t>> findFraction( double x )
      {
        for ( std::int64_t q = 1; q <= 100; ++q ) {
          const double p = std::round( x * static_cast<double>( q ) );
          if ( ncabs( p / static_cast<double>( q ) - x ) < 1e-15 )
            return std::make_pair( static_cast<std::int64_t>( p ), q );
        }
        return NullOpt;
      }

      //Formula text, with counts divided by the gcd of the integral ones:
      std::string formulaText( const NamedCounts& cf )
      {
        std::int64_t gcd = 0;
        for ( auto& e : cf )
          if ( isNearInt( e.second ) )
            gcd = ncconstexpr_gcd( gcd, static_cast<std::int64_t>(
                                     std::trunc( e.second ) ) );
        const double g = static_cast<double>( gcd ? gcd : 1 );
        std::ostringstream ss;
        for ( auto& e : cf ) {
          const double count = ( isNearInt( e.second )
                                 ? std::floor( e.second / g )
                                 : e.second / g );
          if ( e.first.back() >= '0' && e.first.back() <= '9' )
            ss << '{' << e.first << '}';
          else
            ss << e.first;
          if ( count != 1.0 )
            ss << fmt( count, "%g" );
        }
        return ss.str();
      }
    }
  }
}

std::string NCAU::formatChemicalFormula( NamedCounts cf )
{
#ifndef NDEBUG
  for ( auto& e : cf )
    nc_assert_always( !e.first.empty() && e.second > 0.0
                      && e.second <= 1e15 );
#endif
  if ( cf.size() == 1 )
    return cf.front().first;
  //Merge duplicates:
  NamedCounts merged;
  for ( auto& e : cf ) {
    const std::string n = ( e.first == "H2" ? "D"
                            : ( e.first == "H3" ? "T" : e.first ) );
    auto it = std::find_if( merged.begin(), merged.end(),
                            [&n]( const std::pair<std::string,double>& m )
                            { return m.first == n; } );
    if ( it == merged.end() )
      merged.emplace_back( n, e.second );
    else
      it->second += e.second;
  }
  cf = std::move( merged );
  //Hill system: C first and then hydrogen (if there is C), else by name:
  const bool hasC = std::any_of( cf.begin(), cf.end(),
                                 []( const std::pair<std::string,double>& e )
                                 { return e.first == "C"; } );
  auto rank = [hasC]( const std::string& n )
  {
    if ( !hasC )
      return 0;
    if ( n == "C" )
      return -2;
    const bool hydrogen = ( n == "H" || n == "D" || n == "T"
                            || ( n.size() > 1 && n[0] == 'H'
                                 && contains_only( n.substr( 1 ),
                                                   "0123456789" ) ) );
    return hydrogen ? -1 : 0;
  };
  std::sort( cf.begin(), cf.end(),
             [&rank]( const std::pair<std::string,double>& a,
                      const std::pair<std::string,double>& b )
             {
               const int ra = rank( a.first ), rb = rank( b.first );
               return ra != rb ? ra < rb : a < b;
             } );
  //Alternative with non-integral counts which are fractions p/q scaled by the
  //lcm of their q (useless at 10000 or more, as some count is then >= 100):
  std::int64_t factor = 1;
  bool anyFraction = false;
  for ( auto& e : cf ) {
    if ( isNearInt( e.second ) )
      continue;
    const auto ff = findFraction( e.second );
    if ( !ff.has_value() )
      continue;
    anyFraction = true;
    const auto q = ff.value().second;
    factor *= q / ncconstexpr_gcd( factor, q );
    if ( factor >= 10000 )
      break;
  }
  const std::string f1 = formulaText( cf );
  if ( !anyFraction || factor >= 10000 )
    return f1;
  NamedCounts alt;
  for ( auto& e : cf ) {
    Optional<std::pair<std::int64_t,std::int64_t>> ff;
    if ( !isNearInt( e.second ) )
      ff = findFraction( e.second );
    const double v = ( ff.has_value()
                       ? static_cast<double>( ff.value().first
                                              * ( factor
                                                  / ff.value().second ) )
                       : e.second * static_cast<double>( factor ) );
    if ( !( v < 100.0 ) )
      return f1;
    alt.emplace_back( e.first, v );
  }
  const std::string f2 = formulaText( alt );
  return f1.size() < f2.size() ? f1 : f2;
}

NCAU::DecodedChemForm
NCAU::normaliseSimpleChemicalFormula( const DecodedChemForm& input )
{
  //Merge duplicates:
  DecodedChemForm res;
  for ( const auto& e : input ) {
    nc_assert( e.second.isElement() );
    bool found = false;
    for ( auto& er : res ) {
      if ( er.second.Z() == e.second.Z() ) {
        er.first += e.first;
        found = true;
        break;
      }
    }
    if ( !found )
      res.push_back( e );
  }
  //Sort according to the hill system. First we must know if there are any
  //carbon atoms:
  const bool hasCarbon = [&res]()
  {
    for ( auto& e : res )
      if ( e.second.Z() == 6 )
        return true;
    return false;
  }();

  //Sort:
  auto sortValue = [&hasCarbon]( const AtomSymbol& atom ) -> const std::string&
  {
    nc_assert( atom.isElement() );
    const auto zval = atom.Z();
    const std::string& name = elementZToName(zval);
    nc_assert(!name.empty());

    if ( !hasCarbon || ( zval!=1 && zval!=6 ) )
      return name;
    static const std::string hillC("Aa");
    static const std::string hillH("Ab");
    nc_assert( hillC < hillH );
    nc_assert( hillC < "Ac"_s );
    nc_assert( "Ac"_s < "Ag"_s );
    nc_assert( "Ac"_s < "B"_s );
    return zval == 6 ? hillC : hillH;
  };
  std::stable_sort(res.begin(),res.end(),
                   [&sortValue]( const DecodedChemForm::value_type& a,
                                 const DecodedChemForm::value_type& b )
                   {
                     const std::string& sortA = sortValue(a.second);
                     const std::string& sortB = sortValue(b.second);
                     if ( sortA != sortB )
                       return sortA < sortB;
                     return a.first < b.first;
                   });
  return res;
}

std::string NCAU::AtomSymbol::prettyName() const
{
  if ( isCustomMarker() )
    return m_a == 1 ? std::string("X") : "X" + std::to_string( m_a - 1 );
  if ( m_z == 1 && ( m_a == 2 || m_a == 3 ) )
    return m_a == 2 ? "D" : "T";
  const auto& nme = elementZToName( m_z );
  return m_a ? nme + std::to_string( m_a ) : nme;
}

NCAU::AtomComposition
NCAU::normaliseAtomComposition( const AtomComposition& in )
{
  AtomComposition c = in;
  if ( c.names.empty() )
    NCRYSTAL_THROW(BadInput,"Invalid composition (no entries)");
  nc_assert_always( c.names.size() == c.fractions.size() );
  StableSum fractot;
  for ( auto i : ncrange( c.names.size() ) ) {
    const double fr = c.fractions[i];
    if ( !( fr > 0.0 && fr <= 1.0 ) )
      NCRYSTAL_THROW2(BadInput,"Invalid composition: fraction "
                      <<fmt( fr )<<" is not in (0,1]");
    auto& nme = c.names[i];
    bool ok = !nme.empty();
    for ( char ch : nme )
      ok = ok && isAlphaNumeric( ch );//(also rejects non-ASCII characters)
    Optional<AtomSymbol> a;
    if ( ok )
      a.emplace( nme );
    if ( !ok || !( a.value().isElement() || a.value().isIsotope() ) )
      NCRYSTAL_THROW2(BadInput,"Invalid composition: invalid element or"
                      " isotope identifier \""<<nme<<"\"");
    nme = a.value().prettyName();
    fractot.add( fr );
  }
  const double tot = fractot.sum();
  if ( !( ncabs( tot - 1.0 ) <= 1e-5 ) )
    NCRYSTAL_THROW(BadInput,"Invalid composition: fractions do not sum to 1");

  //Merge by name, rescale to sum to 1, and sort by decreasing fraction (then
  //name):
  SmallVector<std::pair<double,std::string>,4> sorted;
  for ( auto i : ncrange( c.names.size() ) ) {
    const auto& nme = c.names[i];
    bool seen = false;
    for ( auto j : ncrange( i ) )
      seen = seen || c.names[j] == nme;
    if ( seen )
      continue;
    StableSum f;
    for ( auto j : ncrange( i, c.names.size() ) )
      if ( c.names[j] == nme )
        f.add( c.fractions[j] );
    sorted.emplace_back( -( f.sum() / tot ), nme );
  }
  std::sort( sorted.begin(), sorted.end() );
  AtomComposition res;
  for ( auto& e : sorted ) {
    res.names.push_back( std::move( e.second ) );
    res.fractions.push_back( -e.first );
  }
  return res;
}
