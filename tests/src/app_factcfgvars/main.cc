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

//Tests of cfg-string variables provided by factories ("<prefix>.<name>"):
//registration, parsing and normalisation, output, cache keys, typed access,
//and the check that all variables of info factories were used.

#include "NCrystal/NCrystal.hh"
#include "NCrystal/internal/ncmat/NCLoadNCMAT.hh"
#include "NCrystal/internal/cfgutils/NCFactCfg.hh"
#include "NCrystal/internal/cfgutils/NCCfgVars.hh"
#include "NCrystal/internal/cfgutils/NCCfgManip.hh"
#include <iostream>
#include <sstream>
#include <cctype>

namespace NC = NCrystal;
namespace NCF = NCrystal::FactImpl;

namespace {

  void expectError( const std::string& descr, const std::function<void()>& fct )
  {
    try {
      fct();
    } catch ( NC::Error::Exception& e ) {
      std::cout << descr << " -> " << e.getTypeName() << ": " << e.what()
                << std::endl;
      return;
    }
    std::cout << descr << " -> ERROR: no exception!" << std::endl;
    nc_assert_always(false);
  }

  //For reading an Info variable from the wrong request type:
  const NC::FactCfg::VarInt* g_tinfo_num = nullptr;

  //Info factory for files with extension .tinfo: an NCMAT file with an extra
  //initial line (so it is not recognised as NCMAT data):
  class TestInfoFactory final : public NCF::InfoFactory {
    NC::FactCfg::VarTemp m_utemp{ "tinfo", "utemp",
                             "Some temperature (if not set: from the data).",
                             NC::NullOpt };
    NC::FactCfg::VarBool m_flag{ "tinfo", "flag", "Some flag.", false };
    NC::FactCfg::VarChoice m_mode{ "tinfo", "mode", "Some mode.", {"aa","bb"},
                              std::string("aa") };
    NC::FactCfg::VarLength m_len{ "tinfo", "len", "Some length.", 1.0, 0.0 };
    NC::FactCfg::VarInt m_n{ "tinfo", "num", "Some integer.",
                        std::int64_t(3), 1, 10 };
    NC::FactCfg::VarStr m_label{ "tinfo", "label", "Some label.", NC::NullOpt };
    NC::FactCfg::VarAngle m_ang{ "tinfo", "ang", "Some angle.", NC::NullOpt };
    NC::FactCfg::VarEnergy m_ekin{ "tinfo", "ekin", "Some energy.",
                                     NC::NeutronEnergy{0.025} };
    NC::FactCfg::VarPressure m_pres{ "tinfo", "pres", "Some pressure.",
                                     NC::Pressure::one_atm() };
    NC::FactCfg::VarVector m_dir{ "tinfo", "dir", "Some vector.",
                             NC::ThreeVector{ 0.0, 0.0, 1.0 } };
    NC::FactCfg::VarDbl m_frac{ "tinfo", "frac", "Some fraction.",
                                0.5, 0.0, 1.0 };
    NC::FactCfg::VarCustom m_code{ "tinfo", "code", "Some upper-case code.",
                              NC::NullOpt,
                              []( const std::string& s )
                              {
                                auto r = NC::StrView(s).trimmed().to_string();
                                for ( auto& c : r )
                                  c = static_cast<char>( std::toupper(c) );
                                return r;
                              } };
  public:
    TestInfoFactory() { g_tinfo_num = &m_n; }
    const char * name() const noexcept override { return "testinfofact"; }
    std::string cfgVarPrefix() const override { return "tinfo"; }
    NC::FactCfg::VarDefList cfgVarDefs() const override
    {
      return { m_utemp.def(), m_flag.def(), m_mode.def(), m_len.def(),
               m_n.def(), m_label.def(), m_ang.def(), m_ekin.def(),
               m_dir.def(), m_frac.def(), m_code.def(), m_pres.def() };
    }
    Priority query( const NCF::InfoRequest& req ) const override
    {
      return req.getDataType() == "tinfo" ? Priority{999} : Priority::Unable;
    }
    NC::InfoPtr produce( const NCF::InfoRequest& req ) const override
    {
      auto ut = m_utemp.getOpt( req );
      auto label = m_label.getOpt( req );
      std::cout << "    [testinfofact produce: utemp="
                << ( ut.has_value()
                     ? NC::dbl2shortstr( ut.value().dbl() ).to_string()
                     : "unset" )
                << " flag=" << m_flag.get( req )
                << " mode=" << m_mode.get( req )
                << " len=" << m_len.get( req )
                << " num=" << m_n.get( req )
                << " label=" << ( label.has_value() ? label.value() : "unset" )
                << " ekin=" << m_ekin.get( req ).dbl()
                << " dir=" << m_dir.get( req )
                << " pres=" << m_pres.get( req ).dbl()
                << "]" << std::endl;
      auto s = req.textData().rawDataCopy();
      s = s.substr( s.find('\n') + 1 );
      NC::TextData td( NC::RawStrData( std::move(s) ),
                       NC::TextData::DataType{"ncmat"} );
      return NC::makeSO<const NC::Info>( NC::loadNCMAT( td ) );
    }
  };

  //Scatter factory used only on explicit request, scaling the standard
  //physics by a factor:
  class TestScatFactory final : public NCF::ScatterFactory {
    NC::FactCfg::VarDbl m_scale{ "tscat", "scale", "Scale factor.", 2.0, 0.0 };
  public:
    const char * name() const noexcept override { return "testscatfact"; }
    std::string cfgVarPrefix() const override { return "tscat"; }
    NC::FactCfg::VarDefList cfgVarDefs() const override
    {
      return { m_scale.def() };
    }
    Priority query( const NCF::ScatterRequest& ) const override
    {
      return Priority::OnlyOnExplicitRequest;
    }
    ProcPtr produce( const NCF::ScatterRequest& req ) const override
    {
      std::cout << "    [testscatfact produce: scale=" << m_scale.get( req )
                << "]" << std::endl;
      NC::ProcImpl::ProcComposition::ComponentList cl;
      cl.emplace_back( m_scale.get( req ), globalCreateScatter( req ) );
      return NC::ProcImpl::ProcComposition::consumeAndCombine( std::move(cl) );
    }
  };

  class TestAbsFactory final : public NCF::AbsorptionFactory {
    NC::FactCfg::VarDbl m_f{ "tabs", "factor", "Some factor.", 3.0, 0.0 };
  public:
    const char * name() const noexcept override { return "testabsfact"; }
    std::string cfgVarPrefix() const override { return "tabs"; }
    NC::FactCfg::VarDefList cfgVarDefs() const override
    {
      return { m_f.def() };
    }
    Priority query( const NCF::AbsorptionRequest& ) const override
    {
      return Priority::OnlyOnExplicitRequest;
    }
    ProcPtr produce( const NCF::AbsorptionRequest& req ) const override
    {
      std::cout << "    [testabsfact produce: factor=" << m_f.get( req )
                << "]" << std::endl;
      return NC::ProcImpl::getGlobalNullAbsorption();
    }
  };

  //TextData factories can not have variables:
  class TestTDFactory final : public NCF::TextDataFactory {
  public:
    const char * name() const noexcept override { return "testtdfact"; }
    std::string cfgVarPrefix() const override { return "ttd"; }
    Priority query( const NC::TextDataPath& ) const override
    {
      return Priority::Unable;
    }
    NC::TextDataSource produce( const NC::TextDataPath& ) const override
    {
      NCRYSTAL_THROW(LogicError,"should not be called");
    }
    BrowseList browse() const override { return {}; }
  };

  //For tests of invalid definitions:
  class BadInfoFactory final : public NCF::InfoFactory {
    std::string m_name, m_prefix;
    NC::FactCfg::VarDefList m_defs;
  public:
    BadInfoFactory( std::string n, std::string p, NC::FactCfg::VarDefList d )
      : m_name(std::move(n)), m_prefix(std::move(p)), m_defs(std::move(d)) {}
    const char * name() const noexcept override { return m_name.c_str(); }
    std::string cfgVarPrefix() const override { return m_prefix; }
    NC::FactCfg::VarDefList cfgVarDefs() const override { return m_defs; }
    Priority query( const NCF::InfoRequest& ) const override
    {
      return Priority::Unable;
    }
    NC::InfoPtr produce( const NCF::InfoRequest& ) const override
    {
      NCRYSTAL_THROW(LogicError,"should not be called");
    }
  };

  NC::FactCfg::VarDef strDef( std::string prefix, std::string name,
                              std::string descr = "Descr." )
  {
    return NC::FactCfg::VarStr( std::move(prefix), std::move(name),
                                std::move(descr), NC::NullOpt ).def();
  }

  void testBadDefs()
  {
    std::cout << "==== Invalid definitions:" << std::endl;
    auto reg = []( std::string prefix, NC::FactCfg::VarDefList defs )
    {
      static int i = 0;
      auto name = "badfact" + std::to_string(i++);
      NCF::registerFactory( NC::ncmake_unique<BadInfoFactory>( name,
                                                               prefix,
                                                               defs ) );
    };
    auto bad = [&reg]( const char * descr, std::string prefix,
                       NC::FactCfg::VarDefList defs )
    {
      expectError( descr, [&](){ reg( prefix, defs ); } );
    };
    bad( "prefix too short", "ab", {} );
    bad( "prefix too long", "abcdefghijklmnopq", {} );
    bad( "prefix with uppercase", "aBc", {} );
    bad( "prefix starting with digit", "1abc", {} );
    bad( "prefix already used", "tinfo", {} );
    bad( "variables without prefix", "", { strDef("","abc") } );
    bad( "variable with other prefix", "badp", { strDef("othr","abc") } );
    bad( "invalid variable name", "badp", { strDef("badp","a.b") } );
    bad( "duplicate variable names", "badp",
         { strDef("badp","abc"), strDef("badp","abc") } );
    bad( "missing description", "badp", { strDef("badp","abc","") } );
    expectError( "default out of range", []()
    {
      NC::FactCfg::VarInt( "badp", "abc", "Descr.", std::int64_t(20), 1, 10 );
    } );
    expectError( "default below lower limit", []()
    {
      NC::FactCfg::VarInt( "badp", "abc", "Descr.", std::int64_t(-1), 0 );
    } );
    expectError( "default above upper limit", []()
    {
      NC::FactCfg::VarLength( "badp", "abc", "Descr.", 20.0, -NC::kInfinity,
                              10.0 );
    } );
    expectError( "infinite default", []()
    {
      NC::FactCfg::VarDbl( "badp", "abc", "Descr.", NC::kInfinity );
    } );
    using NormFct = NC::FactCfg::VarCustom::NormaliseFct;
    auto custom = []( const char * name, NC::Optional<std::string> dflt,
                      NormFct f )
    {
      return NC::FactCfg::VarCustom( "badw", name, "Descr.",
                                     std::move(dflt), std::move(f) );
    };
    NormFct addx = []( const std::string& s ) { return s + "x"; };
    NormFct addquote = []( const std::string& s ) { return s + "\""; };
    NormFct addws = []( const std::string& s ) { return s + " "; };
    expectError( "non-idempotent normaliser",
                 [&](){ custom( "abc", std::string("a"), addx ); } );
    expectError( "normaliser adding whitespace",
                 [&](){ custom( "abc", std::string("a"), addws ); } );
    //Failed registrations must not reserve prefixes:
    reg( "badp", { strDef("badp","abc") } );
    std::cout << "registered badp.abc after failed attempts" << std::endl;
    //Also checked when parsing values:
    reg( "badw", { custom( "abc", NC::NullOpt, addws ).def() } );
    expectError( "normaliser adding whitespace (parsing)", []()
    {
      NC::MatCfg( "Al_sg225.ncmat;badw.abc=a" );
    } );
    reg( "badq", { NC::FactCfg::VarCustom( "badq", "abc", "Descr.",
                                           NC::NullOpt, addquote ).def() } );
    expectError( "normaliser adding forbidden character", []()
    {
      NC::MatCfg( "Al_sg225.ncmat;badq.abc=a" );
    } );
    expectError( "TextData factory with variables", []()
    {
      NCF::registerFactory( NC::ncmake_unique<TestTDFactory>() );
    } );
  }

  void testIdempotence()
  {
    //Normalising an already normalised value must not change it:
    std::cout << "==== Idempotence:" << std::endl;
    auto norm = []( const std::string& cfgstr )
    {
      auto data = NC::Cfg::CfgData();
      auto toplvl = NC::Cfg::CfgManip::applyStrCfg( data, cfgstr );
      nc_assert_always( toplvl.empty() );
      std::ostringstream out;
      out << data;
      return out.str();
    };
    for ( auto& e : { "tinfo.len=1.80Aa", "tinfo.len=1nm", "tinfo.len=1e5Aa",
                      "tinfo.len=0.00012mm", "tinfo.len=1e-4",
                      "tinfo.len=10 nm", "tinfo.len=1234567.5Aa",
                      "tinfo.len=0", "tinfo.utemp=20C", "tinfo.utemp=293.15K",
                      "tinfo.utemp=100F", "tinfo.utemp=-40C",
                      "tinfo.utemp=1e3K", "tinfo.ang=90deg", "tinfo.ang=1.5",
                      "tinfo.ang=30arcmin", "tinfo.ekin=7meV",
                      "tinfo.ekin=25.30meV", "tinfo.ekin=1e-3",
                      "tinfo.ekin=2keV", "tinfo.ekin=100neV",
                      "tinfo.dir=1,0,-2500", "tinfo.dir=1e5,2.50,0.000",
                      "tinfo.frac=0.25", "tinfo.frac=2.5e-1",
                      "tinfo.frac=1e-4", "tinfo.num=007", "tinfo.flag=true",
                      "tinfo.flag=0", "tinfo.mode=bb", "tinfo.label=abc",
                      "tinfo.code=ab1", "tinfo.pres=1bar",
                      "tinfo.pres=101325", "tinfo.pres=2atm",
                      "tinfo.pres=10 kPa", "tinfo.pres=1e5Pa" } ) {
      const std::string n1 = norm( e );
      const std::string n2 = norm( n1 );
      std::cout << "\"" << e << "\" -> \"" << n1 << "\"" << std::endl;
      nc_assert_always( n1 == n2 );
    }
  }

  void testDocs()
  {
    std::cout << "==== Documentation:" << std::endl;
    std::ostringstream ss;
    NC::Cfg::dumpCfgVarList( ss, NC::Cfg::CfgVarListMode::TXT_FULL );
    auto s = ss.str();
    std::cout << s.substr( s.find("Parameters with prefix") ) << std::flush;
    std::ostringstream ssjson;
    NC::Cfg::dumpCfgVarList( ssjson, NC::Cfg::CfgVarListMode::JSON );
    auto js = ssjson.str();
    auto i = js.find("{\"group_description\":"
                     "\"Parameters with prefix \\\"tinfo");
    nc_assert_always( i != std::string::npos );
    std::cout << "JSON: " << js.substr( i, 260 ) << "..." << std::endl;
  }

  void testDocumentedDefaults()
  {
    //The documented default values of the factory variables must survive
    //cfg-string normalisation:
    std::cout << "==== Documented defaults:" << std::endl;
    std::ostringstream ss;
    NC::Cfg::dumpCfgVarList( ss, NC::Cfg::CfgVarListMode::TXT_FULL );
    std::istringstream lines( ss.str() );
    std::string line, name;
    bool infactvars = false;
    while ( std::getline( lines, line ) ) {
      if ( line.rfind( "Parameters with prefix", 0 ) == 0 )
        infactvars = true;
      if ( !infactvars )
        continue;
      if ( line.size() > 3 && line.rfind( "  ", 0 ) == 0 && line[2] != ' '
           && line.back() == ':' )
        name = line.substr( 2, line.size() - 3 );
      const std::string key = "    Default value: ";
      if ( line.rfind( key, 0 ) != 0 )
        continue;
      //Documented with unit (in the base unit) or quotes, like built-ins:
      std::string val = line.substr( key.size() );
      auto varid = NC::Cfg::varIdFromName( name );
      nc_assert_always( varid.has_value() );
      const auto& vi = NC::Cfg::varInfo( varid.value() );
      if ( vi.hasUnits() ) {
        const std::string sfx = std::string(" ") + vi.actualUnitName();
        nc_assert_always( val.size() > sfx.size()
                          && val.substr( val.size() - sfx.size() ) == sfx );
        val.resize( val.size() - sfx.size() );
      }
      if ( val.size() >= 2 && val.front() == '"' && val.back() == '"' )
        val = val.substr( 1, val.size() - 2 );
      const std::string cfgstr = name + "=" + val;
      auto data = NC::Cfg::CfgData();
      auto toplvl = NC::Cfg::CfgManip::applyStrCfg( data, cfgstr );
      nc_assert_always( toplvl.empty() );
      std::ostringstream out;
      out << data;
      std::cout << "\"" << cfgstr << "\" -> \"" << out.str() << "\""
                << std::endl;
      nc_assert_always( out.str() == cfgstr );
    }
  }

  void testParsing()
  {
    std::cout << "==== Parsing and normalisation:" << std::endl;
    auto show = []( const std::string& cfgstr )
    {
      NC::MatCfg cfg( cfgstr );
      std::cout << "\"" << cfgstr << "\"\n  -> \"" << cfg.toStrCfg() << "\""
                << std::endl;
      auto js = cfg.toJSONCfg();
      //Show "pars" (of the first phase, if multiphase):
      auto i = js.find("\"pars\"");
      auto iend = js.find( ",\"allpars\"", i );
      std::cout << "  -> JSON " << js.substr( i, iend - i ) << std::endl;
      auto cfg2 = NC::MatCfg( cfg.toStrCfg() );
      nc_assert_always( cfg2.toStrCfg() == cfg.toStrCfg() );
    };
    show( "Al_sg225.ncmat;temp=20C" );
    show( "dummy.tinfo;tinfo.utemp=20C;tinfo.len=5nm;tinfo.num= 7 ;"
          "tinfo.flag=true;tinfo.mode=bb;tinfo.label= hello there ;temp=100K" );
    show( "dummy.tinfo;tinfo.utemp=-20C;tinfo.len=1e5;tinfo.flag=0;"
          "tscat.scale=1e-3" );
    show( "dummy.tinfo;tinfo.utemp=293.15;tinfo.len=0.1m;tinfo.ang=90deg;"
          "tinfo.ekin=2000 eV;tinfo.dir= 1, 0 ,-2.5e3;tinfo.frac=0.25;"
          "tinfo.code= ab1 " );
    show( "dummy.tinfo;tinfo.utemp=300K;tinfo.len=10nm;tinfo.ang=1.5rad;"
          "tinfo.ekin=25meV;tinfo.dir=0,0,0" );
    show( "dummy.tinfo;tinfo.ekin=2.5e-8;tinfo.len=-0" );
    show( "dummy.tinfo;tinfo.ekin=1e6eV;tinfo.ang=0.5deg" );
    show( "phases<0.5*dummy.tinfo;tinfo.num=2&0.5*Al_sg225.ncmat>;"
          "tinfo.flag=1" );
    auto bad = []( const char * descr, const std::string& extra )
    {
      expectError( descr, [&](){ NC::MatCfg( "Al_sg225.ncmat;" + extra ); } );
    };
    bad( "unknown variable", "tinfo.foo=1" );
    bad( "unknown prefix", "zzz.foo=1" );
    bad( "bad temperature", "tinfo.utemp=-1" );
    bad( "bad temperature unit", "tinfo.utemp=1Aa" );
    bad( "bad bool", "tinfo.flag=yes" );
    bad( "bad choice", "tinfo.mode=cc" );
    bad( "length out of range", "tinfo.len=-1nm" );
    bad( "int out of range", "tinfo.num=11" );
    bad( "int not int", "tinfo.num=1.5" );
    bad( "bad energy unit", "tinfo.ekin=2K" );
    bad( "wavelength as energy", "tinfo.ekin=1.8Aa" );
    bad( "negative energy", "tinfo.ekin=-1meV" );
    bad( "bad vector", "tinfo.dir=1,2" );
    bad( "fraction out of range", "tinfo.frac=1.5" );
    bad( "infinite length", "tinfo.len=inf" );
    bad( "infinity spelled Infinity", "tinfo.len=Infinity" );
    bad( "infinity with unit", "tinfo.len=inf Aa" );
    bad( "infinite vector component", "tinfo.dir=1,0,inf" );
    bad( "zero pressure", "tinfo.pres=0" );
    bad( "negative pressure", "tinfo.pres=-1bar" );
    bad( "too large pressure", "tinfo.pres=1e10bar" );

    //All variables in "allpars", with defaults or null:
    auto js = NC::MatCfg( "dummy.tinfo;tinfo.num=7" ).toJSONCfg();
    auto i = js.find("[\"tinfo.", js.find("\"allpars\"") );
    auto iend = js.find( ",\"phasechoices\"", i );
    std::cout << "allpars: [...," << js.substr( i, iend - i ) << std::endl;
  }

  void testCreation()
  {
    std::cout << "==== Creation, caching and the unused check:" << std::endl;
    auto info = []( const std::string& cfgstr )
    {
      std::cout << "createInfo(\"" << cfgstr << "\")" << std::endl;
      auto i = NCF::createInfo( NC::MatCfg( cfgstr ) );
      std::cout << "  -> OK (density " << i->getDensity() << ")" << std::endl;
      return i;
    };
    auto scat = []( const std::string& cfgstr )
    {
      std::cout << "createScatter(\"" << cfgstr << "\")" << std::endl;
      auto p = NCF::createScatter( NC::MatCfg( cfgstr ) );
      NC::CachePtr cp;
      auto ekin = NC::NeutronEnergy{ NC::wl2ekin(1.8) };
      std::ostringstream ss;
      ss.precision(6);
      ss << p->crossSectionIsotropic( cp, ekin ).dbl();
      std::cout << "  -> OK (xs(1.8Aa) = " << ss.str() << " barn)"
                << std::endl;
    };
    auto absn = []( const std::string& cfgstr )
    {
      NCF::createAbsorption( NC::MatCfg( cfgstr ) );
      std::cout << "createAbsorption(\"" << cfgstr << "\") -> OK"
                << std::endl;
    };
    auto infoErr = []( const char * descr, const std::string& cfgstr )
    {
      expectError( std::string(descr) + " (\"" + cfgstr + "\")",
                   [&](){ NCF::createInfo( NC::MatCfg( cfgstr ) ); } );
    };

    auto i1 = info( "dummy.tinfo;tinfo.utemp=300K" );
    auto i2 = info( "dummy.tinfo;tinfo.utemp=300" );//same cache key
    nc_assert_always( i1->getUniqueID() == i2->getUniqueID() );
    info( "dummy.tinfo" );
    info( "dummy.tinfo;tinfo.utemp=26.85C" );//normalised to 300K as well
    info( "dummy.tinfo;density=2x;tinfo.num=4" );
    const std::string mp = "phases<0.5*dummy.tinfo&0.5*Al_sg225.ncmat>";
    info( mp + ";tinfo.num=5" );
    info( "phases<0.5*dummy.tinfo;tinfo.num=6&0.5*Al_sg225.ncmat>" );
    info( mp + ";tinfo.num=4;phasechoice=0" );
    infoErr( "other phase chosen", mp + ";tinfo.num=4;phasechoice=1" );
    infoErr( "other factory", "Al_sg225.ncmat;tinfo.num=4" );
    infoErr( "factory excluded (no other can load the data)",
             "dummy.tinfo;tinfo.num=4;infofactory=!testinfofact" );
    infoErr( "multiphase without user",
             "phases<0.5*Al_sg225.ncmat&0.5*Cu_sg225.ncmat>;tinfo.num=4" );
    //Variables specific to one phase must be used by that phase:
    info( "phases<0.5*dummy.tinfo;tinfo.num=4&0.5*dummy.tinfo;tinfo.num=7>" );
    infoErr( "phase without user",
             "phases<0.5*dummy.tinfo&0.5*Al_sg225.ncmat;tinfo.num=4>" );
    infoErr( "phase without user",
             "phases<0.5*dummy.tinfo;tinfo.num=3"
             "&0.5*Al_sg225.ncmat;tinfo.num=4>" );
    NCF::createInfo( NC::MatCfg( "Al_sg225.ncmat;tinfo.num=4" ),
                     NCF::NoUnusedCheck );
    std::cout << "createInfo(\"Al_sg225.ncmat;tinfo.num=4\",NoUnusedCheck)"
              << " -> OK" << std::endl;
    info( "Al_sg225.ncmat;tscat.scale=3" );//not an Info variable
    expectError( "NC::createInfo", []()
    {
      NC::createInfo( "Al_sg225.ncmat;tinfo.num=4" );
    } );

    //@OTHERPHASES in NCMAT data (sub-phases loaded with NoUnusedCheck):
    info( "withother.ncmat;tinfo.num=8" );
    infoErr( "OTHERPHASES without user", "withotheral.ncmat;tinfo.num=8" );

    //Variables of scatter factories are not checked like this:
    scat( "Al_sg225.ncmat;scatfactory=testscatfact;tscat.scale=3" );
    scat( "Al_sg225.ncmat;scatfactory=testscatfact" );
    scat( "Al_sg225.ncmat" );
    scat( "phases<0.5*Al_sg225.ncmat&0.5*Cu_sg225.ncmat>;"
          "scatfactory=testscatfact;tscat.scale=4" );
    scat( "Al_sg225.ncmat;tscat.scale=3" );
    absn( "Al_sg225.ncmat;tscat.scale=3" );

    //But Info variables are also checked when creating processes:
    scat( "dummy.tinfo;tinfo.num=9" );
    expectError( "info var in createScatter", []()
    {
      NCF::createScatter( NC::MatCfg( "Al_sg225.ncmat;tinfo.num=4" ) );
    } );
    expectError( "info var in createAbsorption", []()
    {
      NCF::createAbsorption( NC::MatCfg( "Al_sg225.ncmat;tinfo.num=4" ) );
    } );

    //Absorption factory variables:
    absn( "Al_sg225.ncmat;absnfactory=testabsfact" );
    absn( "Al_sg225.ncmat;absnfactory=testabsfact;tabs.factor=2" );

    //Programming errors when reading values:
    expectError( "info var read from ScatterRequest", []()
    {
      g_tinfo_num->get( NCF::ScatterRequest( NC::MatCfg( "Al_sg225.ncmat" ) ) );
    } );
    expectError( "unregistered variable", []()
    {
      NC::FactCfg::VarInt v( "tinfo", "unreg", "Descr.", std::int64_t(1) );
      v.get( NCF::InfoRequest( NC::MatCfg( "Al_sg225.ncmat" ) ) );
    } );
  }
  void testDirectParse()
  {
    std::cout << "==== directParse and open range bounds:" << std::endl;
    namespace FC = NC::FactCfg;
    using B = FC::Bounds;
    auto line = []( const std::string& what,
                    const std::function<std::string()>& f )
    {
      std::string res;
      try {
        res = f();
      } catch ( NC::Error::Exception& e ) {
        res = std::string( e.getTypeName() ) + ": " + e.what();
      }
      std::cout << what << " -> " << res << std::endl;
    };
    auto F = []( double x )
    {
      std::ostringstream ss;
      ss << NC::fmt( x );
      return ss.str();
    };
    auto dbl = [&line,&F]( const auto& v, const char * raw )
    {
      line( v.fullName() + " \"" + raw + "\"",
            [&](){ return F( v.directParse( raw ).value() ); } );
    };
    FC::VarDbl d_closed{ "tdp", "closed", "D.", 0.5, 0.0, 1.0 };
    FC::VarDbl d_openmin{ "tdp", "openmin", "D.", 0.001, 0.0, 0.05,
                          B::OpenMin };
    FC::VarDbl d_openmax{ "tdp", "openmax", "D.", 0.5, 0.0, 1.0, B::OpenMax };
    FC::VarDbl d_open{ "tdp", "open", "D.", 0.5, 0.0, 1.0, B::Open };
    FC::VarDbl d_pos{ "tdp", "pos", "D.", 1.0, 0.0, NC::kInfinity,
                      B::OpenMin };
    FC::VarDbl d_neg{ "tdp", "neg", "D.", -1.0, -NC::kInfinity, 0.0,
                      B::OpenMax };
    FC::VarDbl d_any{ "tdp", "any", "D.", 0.0, -NC::kInfinity, NC::kInfinity,
                      B::Open };
    for ( auto raw : { "0", "1", "0.5", " 1e-3 " } )
      dbl( d_closed, raw );
    for ( auto raw : { "0", "1e-300", "0.05", "0.0500001", "-1" } )
      dbl( d_openmin, raw );
    for ( auto raw : { "0", "1", "0.999" } )
      dbl( d_openmax, raw );
    for ( auto raw : { "0", "1", "0.5" } )
      dbl( d_open, raw );
    for ( auto raw : { "0", "-0", "1e300" } )
      dbl( d_pos, raw );
    for ( auto raw : { "0", "-1e-300" } )
      dbl( d_neg, raw );
    for ( auto raw : { "-1e300", "1e300", "inf", "nan", "abc", "", "1;2" } )
      dbl( d_any, raw );

    FC::VarLength len{ "tdp", "len", "L.", 0.01, 0.0, 0.5, B::OpenMin };
    for ( auto raw : { "0.01", "0.02nm", "0.1nm", "0Aa", "0.5Aa", "1e-3K" } )
      dbl( len, raw );
    FC::VarAngle ang{ "tdp", "ang", "A.", NC::NullOpt, 0.0, NC::kPi, B::Open };
    for ( auto raw : { "90deg", "0deg", "180deg" } )
      dbl( ang, raw );

    //Other types:
    FC::VarTemp tmp{ "tdp", "temp", "T.", NC::NullOpt };
    FC::VarBool flag{ "tdp", "flag", "B.", false };
    FC::VarInt num{ "tdp", "num", "I.", std::int64_t(3), 1, 10 };
    FC::VarStr str{ "tdp", "str", "S.", NC::NullOpt };
    FC::VarChoice ch{ "tdp", "ch", "C.", {"aa","bb"}, std::string("aa") };
    FC::VarVector vec{ "tdp", "vec", "V.", NC::NullOpt };
    FC::VarEnergy ekin{ "tdp", "ekin", "E.", NC::NullOpt };
    FC::VarPressure pres{ "tdp", "pres", "P.", NC::NullOpt };
    FC::VarCustom up{ "tdp", "up", "U.", NC::NullOpt,
                      []( const std::string& s )
                      {
                        auto r = NC::StrView(s).trimmed().to_string();
                        if ( r.empty() )
                          NCRYSTAL_THROW(BadInput,"Empty tdp.up value");
                        for ( auto& c : r )
                          c = static_cast<char>( std::toupper(c) );
                        return r;
                      } };
    line( "temp \"20C\"",
          [&](){ return F(tmp.directParse("20C").value().dbl()); } );
    line( "temp \"-1K\"",
          [&](){ return F(tmp.directParse("-1K").value().dbl()); } );
    line( "flag \"true\"",
          [&](){ return std::to_string(flag.directParse("true").value()); } );
    line( "flag \" 0 \"",
          [&](){ return std::to_string(flag.directParse(" 0 ").value()); } );
    line( "flag \"yes\"",
          [&](){ return std::to_string(flag.directParse("yes").value()); } );
    line( "num \"10\"",
          [&](){ return std::to_string(num.directParse("10").value()); } );
    line( "num \"11\"",
          [&](){ return std::to_string(num.directParse("11").value()); } );
    line( "str \" a b \"",
          [&](){ return '"'+str.directParse(" a b ").value()+'"'; } );
    line( "str \"a=b\"", [&](){ return str.directParse("a=b").value(); } );
    line( "ch \"bb\"", [&](){ return ch.directParse("bb").value(); } );
    line( "ch \"cc\"", [&](){ return ch.directParse("cc").value(); } );
    line( "vec \"1,2,3\"", [&]()
    {
      std::ostringstream ss;
      ss << vec.directParse("1,2,3").value();
      return ss.str();
    } );
    line( "ekin \"25meV\"",
          [&](){ return F(ekin.directParse("25meV").value().dbl()); } );
    line( "pres \"1bar\"",
          [&](){ return F(pres.directParse("1bar").value().dbl()); } );
    line( "pres \"1e10bar\"",
          [&](){ return F(pres.directParse("1e10bar").value().dbl()); } );
    line( "up \" ab \"", [&](){ return up.directParse(" ab ").value(); } );
    line( "up \"\"", [&](){ return up.directParse("").value(); } );

    //Without a value: the default (if any):
    line( "defaults", [&]()
    {
      const NC::StrView none( NC::NullOpt );
      std::ostringstream ss;
      ss << F( d_openmin.directParse( none ).value() ) << ' '
         << F( len.directParse( none ).value() ) << ' '
         << ch.directParse( none ).value() << ' '
         << flag.directParse( none ).value() << ' '
         << num.directParse( none ).value() << ' '
         << ( tmp.directParse( none ).has_value() ? "set" : "unset" ) << ' '
         << ( ang.directParse( none ).has_value() ? "set" : "unset" );
      return ss.str();
    } );

    //Defaults outside open ranges are programming errors:
    expectError( "default at open lower bound", []()
    {
      FC::VarDbl v( "tdp", "baddef", "D.", 0.0, 0.0, 1.0, B::OpenMin );
    } );
    expectError( "default at open upper bound", []()
    {
      FC::VarLength v( "tdp", "baddef", "D.", 1.0, 0.0, 1.0, B::OpenMax );
    } );
  }
}

int main()
{
  NCF::registerFactory( NC::ncmake_unique<TestInfoFactory>() );
  NCF::registerFactory( NC::ncmake_unique<TestScatFactory>() );
  NCF::registerFactory( NC::ncmake_unique<TestAbsFactory>() );

  std::string al = NCF::createTextData( NC::TextDataPath( "Al_sg225.ncmat" ) )
    ->rawDataCopy();
  NC::DataSources::registerInMemoryFileData( "dummy.tinfo", "TINFO\n" + al );
  NC::DataSources::registerInMemoryFileData( "withother.ncmat",
                                             al + "@OTHERPHASES\n"
                                             "  0.25 dummy.tinfo\n" );
  NC::DataSources::registerInMemoryFileData( "withotheral.ncmat",
                                             al + "@OTHERPHASES\n"
                                             "  0.25 Cu_sg225.ncmat\n" );

  testBadDefs();
  testDocs();
  testDocumentedDefaults();
  testIdempotence();
  testParsing();
  testCreation();
  testDirectParse();
  return 0;
}
