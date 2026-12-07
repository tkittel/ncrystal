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

#include "NCrystal/internal/cif/NCCIFLoad.hh"
#include <iostream>

//Tests of CIF::getSourceMetaData: the metadata of CIF data from its
//provenance items, and the requested database id.

namespace NC = NCrystal;
namespace NCC = NCrystal::CIF;

namespace {

  void test( const char * descr, const std::string& items,
             const char * reqId = "" )
  {
    std::vector<std::string> warnings;
    const NCC::CIFWarnFct warnfct = [&warnings]( const std::string& w )
    {
      warnings.push_back( w );
    };
    const std::string data = ( "data_test\n_cell_length_a 4\n_cell_length_b 4\n"
                               "_cell_length_c 4\n_atom_site_label Al1\n"
                               "_atom_site_fract_x 0\n_atom_site_fract_y 0\n"
                               "_atom_site_fract_z 0\n" ) + items;
    auto doc = NCC::Document::parse(
      NC::makeSO<const NC::TextData>( NC::RawStrData( std::string( data ) ),
                                      NC::TextData::DataType{ "cif" },
                                      NC::DataSourceName( "test.cif" ) ) );
    auto r = NCC::findUniqueStructProvItems( doc, NCC::CIFPermissive::NO,
                                             warnfct );
    std::cout << descr << ":\n";
    try {
      for ( auto& e : NCC::getSourceMetaData( doc, r, reqId, warnfct ) )
        std::cout << "   " << e.first << ": \"" << e.second << "\"\n";
    } catch ( NC::Error::BadInput& e ) {
      std::cout << "   BadInput: " << e.what() << '\n';
    }
    for ( auto& w : warnings )
      std::cout << "   warning: " << w << '\n';
  }
}

int main()
{
  test( "nothing", "" );
  test( "one author, no journal",
        "_publ_section_title 'A title'\n_publ_author_name 'Doe, J.'\n" );
  test( "two authors, journal and year",
        "loop_ _publ_author_name 'Doe, J.' 'Roe, R.'\n"
        "_journal_name_full 'J. Test'\n_journal_year 2001\n" );
  test( "three authors, journal only",
        "loop_ _publ_author_name A B C\n_journal_name_full 'J. Test'\n" );
  test( "several authors without journal",
        "loop_ _publ_author_name A B\n" );
  test( "journal and year without authors",
        "_journal_name_full 'J. Test'\n_journal_year 2001\n" );
  test( "multi-line title",
        "_publ_section_title\n;\nFirst line   \nSecond line\n;\n" );
  test( "DOI and audit items",
        "_journal_paper_doi 10.1000/xyz\n_audit_creation_method 'by hand'\n"
        "_audit_creation_date 2001-01-01\n"
        "loop_ _audit_author_name 'A. B.' 'C. D.'\n" );
  test( "DOI of the primary citation",
        "loop_ _citation_id _citation_doi _citation_title primary"
        " 10.1000/abc 'Cited title'\n" );
  test( "COD and MP ids embedded",
        "_cod_database_code 1234567\n"
        "_[local]_ncrystal_mp_database_code mp-55\n" );
  test( "requested COD id, the same as the embedded one",
        "_cod_database_code 1234567\n", "codid::1234567" );
  test( "requested MP id, with an embedded COD id",
        "_cod_database_code 1234567\n", "mpid::66" );
  test( "requested COD id differing from the embedded one",
        "_cod_database_code 1234567\n", "codid::7654321" );
  test( "requested MP id differing from the embedded one",
        "_[local]_ncrystal_mp_database_code mp-55\n", "mpid::66" );
  test( "requested id without provenance items", "", "codid::1000001" );
  test( "invalid requested ids", "", "codid::12x" );
  test( "invalid requested ids", "", "foo::12" );
  test( "author names with ';' (removed)",
        "loop_ _publ_author_name 'Doe; J.' 'Roe, R.'\n"
        "loop_ _audit_author_name 'A;B'\n" );
  return 0;
}
