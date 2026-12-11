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


#include "NCrystal/internal/cfgutils/NCCfgSplit.hh"
#include "NCrystal/internal/cfgutils/NCCfgTypes.hh"
#include "NCrystal/internal/utils/NCString.hh"

namespace NC = NCrystal;

namespace NCRYSTAL_NAMESPACE {
  namespace Cfg {
    namespace {
      void checkChars( StrView s, StrView forbidden, StrView input,
                       bool requireSimpleASCII )
      {
        auto badchar = ( requireSimpleASCII
                         ? findForbiddenChar( s, forbidden,
                                              ExtraForbidOpt::RequireSimpleASCII )
                         : findForbiddenChar( s, forbidden ) );
        if ( badchar.has_value() )
          NCRYSTAL_THROW2(BadInput,"Forbidden character "<<badchar.value()
                          <<" in configuration string! Problem found in"
                          " string: "<<input);
      }

      //Splits "phases<FRAC1*CFG1&..&FRACN*CFGN>[;PARAMS]" into res:
      void splitMultiPhase( StrView input, SplitCfgStr& res )
      {
        auto badSyntax = [&input]()
        {
          NCRYSTAL_THROW2(BadInput,"Invalid syntax in multiphase configuration "
                          "string: \""<<input<<"\"");
        };
        auto tmp = input.splitTrimmed<2>('<');
        if ( tmp.size() != 2 || tmp.front() != "phases" )
          badSyntax();
        auto tmp2 = tmp.back().splitTrimmed('>');
        if ( tmp2.size() != 2 )
          badSyntax();
        const StrView phases_str = tmp2.front();
        const StrView commoncfgstr = tmp2.back().trimmed();
        if ( !commoncfgstr.empty() && !commoncfgstr.startswith(';') )
          NCRYSTAL_THROW2(BadInput,"Invalid syntax in multiphase configuration "
                          "string: \""<<input<<"\" (the part after the \">\""
                          " character must begin with a \";\" character).");
        res.params = ( commoncfgstr.empty() ? commoncfgstr
                       : commoncfgstr.substr(1) );
        for ( auto&& phasestr : phases_str.splitTrimmed('&') ) {
          auto parts = phasestr.splitTrimmed('*');
          if ( parts.size() != 2 ) {
            //Nice error if user used "&&" instead of "&":
            if ( phases_str.contains(StrView::make("&&")) )
              NCRYSTAL_THROW2(BadInput,"Invalid delimiter (\"&&\" instead of"
                              " the correct \"&\") in multiphase configuration"
                              " string: \""<<input<<"\"");
            badSyntax();
          }
          checkChars( parts.front(), forbidden_chars_non_multiphase, input,
                      true );
          res.phases.push_back( SplitCfgStr::Phase{ parts.front(),
                                                    parts.back() } );
        }
        if ( res.phases.empty() )
          badSyntax();
      }
    }
  }
}

NC::Cfg::SplitCfgStr NC::Cfg::splitCfgStr( StrView input )
{
  checkChars( input, forbidden_chars_multiphase, input, false );
  input = input.trimmed();
  SplitCfgStr res;

  //Multiphase syntax:
  auto pos_MPOnlyChar = input.find_first_of("<>&*");
  if ( pos_MPOnlyChar != StrView::npos ) {
    if ( !input.startswith("phases") )
      NCRYSTAL_THROW2(BadInput,"Invalid syntax in cfg-string "
                      "(\""<<input.at(pos_MPOnlyChar)<< "\" char only "
                      <<"allowed in multi-phase cfgs): \""<<input<<"\"");
    splitMultiPhase( input, res );
    return res;
  }

  //Single phase, split once on ';':
  auto i = input.find(';');
  res.dataname = ( i == StrView::npos ? input : input.substr(0,i).trimmed() );
  res.params = ( i == StrView::npos ? StrView::make("")
                 : input.substr(i+1).trimmed() );
  if ( res.params.startswith( StrView::make("ignorefilecfg") ) )
    NCRYSTAL_THROW(BadInput,"Usage of the \"ignorefilecfg\" keyword in cfg"
                   " strings is obsolete and no longer supported.");
  if ( res.dataname.empty() )
    NCRYSTAL_THROW2(BadInput,"Missing data name in \""<<input<<'"');
  checkChars( res.params, forbidden_chars_non_multiphase, input, true );
  checkChars( res.dataname, forbidden_chars_non_multiphase, input, false );
  return res;
}

NC::SmallVector<NC::Cfg::CfgParam,8> NC::Cfg::splitCfgParams( StrView str )
{
  nc_assert( str.has_value() );
  const char *errintro = "Syntax error in parameter string: ";
  auto badchar_strrep = findForbiddenChar( str, forbidden_chars_non_multiphase,
                                           ExtraForbidOpt::RequireSimpleASCII );
  if ( badchar_strrep.has_value() )
    NCRYSTAL_THROW2(BadInput,errintro<<"forbidden "<<badchar_strrep.value()
                    <<" character encountered.");

  SmallVector<CfgParam,8> res;
  auto it = str.begin();
  auto itE = str.end();
  auto skipWS = [&it,&itE]() { while ( it!=itE && isWhiteSpace(*it) ) ++it; };
  auto skipWSAndSemicolons = [&it,&itE]()
  {
    while ( it!=itE && ( *it==';' || isWhiteSpace(*it)) )
      ++it;
  };
  while (it!=itE) {
    skipWSAndSemicolons();//(skipping empty parts)
    if ( it == itE )
      break;
    //Name, ending at '=' or whitespace:
    auto it2 = it;
    while ( it2 != itE && *it2 != '=' && !isWhiteSpace(*it2) )
      ++it2;
    auto par_str = StrView(it,std::distance(it,it2));
    it = it2;
    skipWS();//spaces before '=' sign
    if ( it==itE || *it!='=' ) {
      if ( par_str.trimmed()=="ignorefilecfg" ) {
        NCRYSTAL_THROW2(BadInput,errintro<<"The \"ignorefilecfg\" keyword is"
                        " no longer supported.");
      } else {
        NCRYSTAL_THROW2(BadInput,errintro<<"missing \"=\" character.");
      }
    }
    ++it;//skip '=' sign
    skipWS();//spaces after '=' sign
    //Value (may be empty), without trailing spaces:
    it2 = it;
    while ( it2 != itE && *it2 != ';' ) {
      if (*it2=='=')
        NCRYSTAL_THROW2(BadInput,errintro<<"unexpected \"=\" character.");
      ++it2;
    }
    auto it3 = it2;
    while ( it2 > it && isWhiteSpace(*std::prev(it2)) )
      --it2;
    res.push_back( CfgParam{ par_str, StrView(it,std::distance(it,it2)) } );
    it = it3;
  }
  return res;
}
