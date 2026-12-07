#ifndef NCrystal_LinkedGroups_hh
#define NCrystal_LinkedGroups_hh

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

#include "NCrystal/internal/utils/NCSpan.hh"

namespace NCRYSTAL_NAMESPACE {

  //Variable of the items for linkedGroups: items i and j agree in it if
  //|values[i]-values[j]| <= tol*max(scales[i],scales[j]).
  struct LinkVariable {
    Span<const double> values;
    Span<const double> scales;
    double tol;
  };

  //Partitions items 0..n-1 (n=cls.size()) into groups, returning the group
  //index of each (0,1,2,... by smallest item). Items are linked if their
  //classes are equal and they agree in all variables. Groups of linked items
  //are split at the largest gap (|a-b|/(tol*max(scales)) of neighbouring
  //values a,b, equal values ordered by scale) of a variable in which not all
  //their items agree, until all pairs in each group are linked. So the result
  //does not depend on the order of the items. A variable absent for a class
  //must have value and scale 0 for its items.
  std::vector<std::size_t> linkedGroups( Span<const std::size_t> cls,
                                         Span<const LinkVariable> vars );

}

#endif
