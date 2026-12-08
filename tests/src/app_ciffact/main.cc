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

#include "NCrystal/factories/NCFact.hh"
#include "NCrystal/factories/NCDataSources.hh"
#include "NCrystal/interfaces/NCInfo.hh"
#include "NCrystal/internal/cif_fact/NCCIFFact.hh"
#include "NCTestUtils/NCTestFindData.hh"
#include <fstream>
#include <iostream>
#include <sstream>

//Tests of the CIF factory: cfg-strings with CIF data, the effect of each
//cif.* variable, errors, and caching.

namespace NC = NCrystal;

namespace {

  std::string cifData( const std::string& sites, const std::string& extra = "",
                       const char * sg = "P m -3 m" )
  {
    return ( "data_test\n_cell_length_a 4\n_cell_length_b 4\n"
             "_cell_length_c 4\n_cell_angle_alpha 90\n_cell_angle_beta 90\n"
             "_cell_angle_gamma 90\n_symmetry_space_group_name_H-M '"
             + std::string( sg ) + "'\n" + extra
             + "loop_\n_atom_site_label\n_atom_site_type_symbol\n"
             "_atom_site_fract_x\n_atom_site_fract_y\n_atom_site_fract_z\n"
             "_atom_site_occupancy\n_atom_site_U_iso_or_equiv\n" + sites );
  }

  void addFile( const char * name, std::string data )
  {
    NC::DataSources::registerInMemoryFileData( name, std::move( data ) );
  }

  void addTestDataFile( const char * name )
  {
    std::ifstream f( nctest::find_test_data( name ) );
    nc_assert_always( f.good() );
    std::ostringstream ss;
    ss << f.rdbuf();
    addFile( name, ss.str() );
  }

  void show( const char * cfgstr )
  {
    std::cout << cfgstr << ":\n";
    try {
      auto info = NC::createInfo( NC::MatCfg( cfgstr ) );
      auto& si = info->getStructureInfo();
      std::cout << "  space group " << si.spacegroup << ", a="
                << NC::fmt( si.lattice_a ) << ", temperature "
                << info->getTemperature() << '\n';
      for ( auto& ai : info->getAtomInfos() ) {
        std::cout << "  " << info->displayLabel( ai.atom().index ) << " ("
                  << ai.atomData().description( false ) << "): "
                  << ai.numberOfPositions() << " positions, occupancy "
                  << NC::fmt( ai.occupancy() );
        if ( ai.msd().has_value() )
          std::cout << ", msd " << NC::fmtg( ai.msd().value() );
        if ( ai.debyeTemp().has_value() )
          std::cout << ", Debye temperature " << ai.debyeTemp().value();
        std::cout << '\n';
      }
    } catch ( NC::Error::Exception& e ) {
      std::cout << "  -> " << e.getTypeName() << ": " << e.what() << '\n';
    }
  }

}

int main()
{
  const std::string temp = "_diffrn_ambient_temperature 293\n";
  const std::string cscl = ( "Cs1 Cs 0 0 0 1 0.02\n"
                             "Cl1 Cl 0.5 0.5 0.5 1 0.01\n" );
  addFile( "cscl.cif", cifData( cscl, temp ) );
  addFile( "cscl_notemp.cif", cifData( cscl ) );
  addFile( "cscl_p1.cif", cifData( cscl, temp, "P 1" ) );
  addFile( "cscl_p1off.cif", cifData( "Cs1 Cs 0 0 0 1 0.02\n"
                                      "Cl1 Cl 0.5 0.5 0.5005 1 0.01\n",
                                      temp, "P 1" ) );
  addFile( "cscl_nou.cif", cifData( "Cs1 Cs 0 0 0 1 ?\n"
                                    "Cl1 Cl 0.5 0.5 0.5 1 ?\n" ) );
  addFile( "cscl_formula.cif",
           cifData( cscl, temp + "_chemical_formula_sum 'Cs Cl2'\n" ) );
  //Two equivalent Al sites (bcc in P1), with slightly different uiso and
  //occupancy values:
  addFile( "bcc_p1.cif", cifData( "Al1 Al 0 0 0 1 0.01\n"
                                  "Al2 Al 0.5 0.5 0.5 0.9996 0.010005\n",
                                  temp, "P 1" ) );

  //Two phases in one file, one data block each (CIF 1.1 and CIF 2.0):
  addTestDataFile( "cif_twophases.cif" );
  addTestDataFile( "cif_twophases_v2.cif" );

  for ( auto c : {
      //Plain loading, and with Info variables:
      "cscl.cif",
      "cscl.cif;temp=200K;dcutoff=1",
      //Each cif.* variable:
      "cscl.cif;cif.refiner=none",
      "cscl_notemp.cif",
      "cscl_notemp.cif;cif.uisotemp=100",
      "cscl.cif;cif.uisotemp=-173.15C",
      "cscl.cif;cif.remap=Cs is 0.75 Rb 0.25 K",
      "cscl.cif;cif.remap=Cs is Rb@Cl is Br",
      "cscl.cif;cif.remap=Cs is H2@Cl is D",
      "cscl.cif;cif.atomdata=Cl 35.45u 9.577fm 1.3b 33.5b",
      "cscl_nou.cif;cif.uisotemp=300",
      "cscl_nou.cif;cif.uisotemp=300;cif.fallbackdt=200",
      "cscl_p1.cif",
      "cscl_p1.cif;cif.spacegroup=P m -3 m",
      "cscl.cif;cif.spacegroup=P 1",
      "cscl_p1.cif;cif.spacegroup=-P 4 2 3 @ 0 0 0",
      "cscl_p1off.cif",
      "cscl_p1off.cif;cif.tol_symprec=0.001",
      "bcc_p1.cif",
      "bcc_p1.cif;cif.nomerge=1",
      "bcc_p1.cif;cif.tol_uij=1e-4",
      "bcc_p1.cif;cif.tol_occu=1e-4",
      "cscl_formula.cif",
      "cscl_formula.cif;cif.permissive=1",
      "cif_twophases.cif;cif.block=nacl",
      "cif_twophases.cif;cif.block=si",
      "cif_twophases_v2.cif;cif.block=NaCl",
      "cif_twophases_v2.cif;cif.block=Si",
      //Errors:
      "cscl.cif;cif.refiner=nosuchrefiner",
      "cscl.cif;cif.tol_symprec=-1",
      "cscl.cif;cif.nomerge=maybe",
      "cscl.cif;cif.nosuchvar=1",
      "cif_twophases.cif",
      "cif_twophases_v2.cif",
      "cif_twophases.cif;cif.block=pattern",
      "cif_twophases.cif;cif.block=nosuchblock",
      "cif_twophases.cif;cif.block=data_si",
      "cscl.cif;cif.block=test",
      "cscl.cif;cif.block=other",
      "cscl.cif;cif.remap=Cs is Rb@Cs is K",
      "cscl.cif;cif.remap=Q is Al",
      "cscl_p1.cif;cif.spacegroup=-P 4 2 3 @ 0 0 1/2",
      "Al_sg225.ncmat;cif.nomerge=1",
      "nosuchfile.cif" } )
    show( c );

  //Caching (the same Info object for the same cfg-string):
  auto a = NC::createInfo( NC::MatCfg( "cscl.cif;cif.uisotemp=100" ) );
  auto b = NC::createInfo( NC::MatCfg( "cscl.cif;cif.uisotemp=100" ) );
  std::cout << "Same Info object for the same cfg-string: "
            << ( a->getUniqueID() == b->getUniqueID() ? "yes" : "no" )
            << '\n';
  auto c = NC::createInfo( NC::MatCfg( "cif_twophases.cif;cif.block=NaCl" ) );
  auto d = NC::createInfo( NC::MatCfg( "cif_twophases.cif;cif.block=nacl" ) );
  std::cout << "Same Info object for cif.block=NaCl and cif.block=nacl: "
            << ( c->getUniqueID() == d->getUniqueID() ? "yes" : "no" )
            << '\n';
  for ( auto cs : { "cif_twophases.cif;cif.block=NaCl",
                    "cif_twophases.cif;cif.block= nacl " } )
    std::cout << "Normalised \"" << cs << "\": \""
              << NC::MatCfg( cs ).toStrCfg() << "\"\n";

  //The NCMAT text of the factory is only for CIF data:
  try {
    NC::CIF::factoryNCMAT( NC::FactImpl::InfoRequest
                           ( NC::MatCfg( "Al_sg225.ncmat" ) ) );
    std::cout << "factoryNCMAT of NCMAT data: no error\n";
  } catch ( NC::Error::BadInput& e ) {
    std::cout << "factoryNCMAT of NCMAT data -> BadInput: " << e.what()
              << '\n';
  }
  return 0;
}
