#ifndef NCrystal_FillHKL_hh
#define NCrystal_FillHKL_hh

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

#include "NCrystal/interfaces/NCInfo.hh"

namespace NCRYSTAL_NAMESPACE {

  // The helper function calculateHKLPlanes finds all (h,k,l) planes and
  // calculates their d-spacings and structure factors (fsquared), based on unit
  // cell info and a few configuration parameters (most importantly the dspacing
  // cutoff value). The function always needs StructureInfo for the unit cell
  // parameters, including atom positions. If the space group number is also
  // available, the constructed HKL groups will be exactly the
  // symmetry-equivalent groups (i.e. of type HKLInfoType::SymEqvGroup).
  // Otherwise the entries will be grouped by calculated (dspacing,fsquared)
  // values (i.e. of type HKLInfoType::ExplicitHKLs). The list of atoms in the
  // unit cell is required to contain mean-squared-displacement information so
  // Debye-Waller factors can be calculated internally.
  //
  // The parameters which can be used to tune the behaviour are:

  struct FillHKLCfg {

    double dcutoff = 0.5; // Angstrom. Same meaning as in NCMatCfg.hh, but must be
                          // specified as a finite (non-zero) value, since it
                          // affects the hkl range searched.

    double dcutoffup = kInfinity; //Angstrom. Same meaning as in NCMatCfg.hh.

    double fsqcut_fraction = 2e-4;// The weakest planes are omitted, as long
                                  // as their share of the sum of
                                  // mult*d*|F|^2 over all planes in the
                                  // d-spacing range (the Bragg cross section
                                  // at short wavelengths) stays below this
                                  // value. Planes with |F|^2 below 1e-8
                                  // times sum(b^2) over the cell are skipped
                                  // already while filling (counted in the
                                  // share). A value of 0 keeps all planes,
                                  // except those with |F|^2 below 1e-300 barn.

    double max_bytes = 48e6;// Memory limit (bytes, as in estimateHKLList
                            // below) for the list while filling it (before
                            // the final fsqcut_fraction cut). A CalcError is
                            // thrown as soon as it is exceeded. The default
                            // allows about a million families.

    //For usage only when a spacegroup number is NOT available:

    double merge_tolerance = 1e-6;// Relative tolerance for Fsquare & dspacing
                                  // comparisons when composing hkl families
                                  // (this is only used when a space group
                                  // number is NOT available).
    // Why 1e-6: Rounding noise between symmetry-equivalent planes reaches
    // ~4e-11 (relative) in F2 for weak reflections near the F2 cut (d agrees
    // to ~1e-16), so 1e-12 splits true families in 25 stdlib materials.
    // Lower values gain almost nothing (1e-10 separates only ~30 accidental
    // near-coincidences in the whole stdlib, with no CPU or memory effect),
    // and families anyway get the average values of their members.

    std::size_t max_buffered_points = 0;// Max hkl points buffered before they
                                        // are merged into families (0 means
                                        // 16MB worth). Only used when a space
                                        // group number is NOT available, and
                                        // mostly intended for testing.

    //For specialised expert usage only, all Debye Waller factors can be forced
    //to be unity. If not set, the default is false unless overridden by an
    //environment variables:
    Optional<bool> use_unit_debye_waller_factor = NullOpt;
  };

  HKLList calculateHKLPlanes( const StructureInfo&,
                              const AtomInfoList&,
                              FillHKLCfg = {} );

  //Estimates for calculateHKLPlanes with the given structure and d-spacing
  //range: the number of families, the time needed (a rough rule of thumb for
  //a single core of a typical machine, usually within a factor of 2), and the
  //memory used (as counted by FillHKLCfg::max_bytes: by the list and the
  //powder Bragg model, or without space group, while filling the list). The
  //family count is based on the number of reciprocal lattice points, and the
  //centring and point group of any space group. It ignores the |F|^2 cut and
  //absences from special positions, so it is usually somewhat high (much
  //higher for small cells, or without a space group if the structure is
  //symmetric), although it can be somewhat low for high symmetry and few
  //families:
  struct HKLListEstimate final {
    double nfamilies = 0.0;
    double seconds = 0.0;
    double bytes = 0.0;
  };
  HKLListEstimate estimateHKLList( const StructureInfo&,
                                   double dcutoff,
                                   double dcutoffup = kInfinity );

  //Estimated largest dcutoff for which the planes with smaller d-spacings
  //carry at most a fraction eps of the coherent elastic (Bragg) cross section
  //at short wavelengths, i.e. of the sum of mult*d*|F|^2 over all planes.
  //Averaged over many planes, |F|^2 is sum_i w_i*exp(-u_i*q^2) with q=2pi/d,
  //w_i=n_i*(occ_i*b_i)^2 for the n_i positions of atom i, and u_i its msd.
  //Summing over all planes, atom i thus contributes in proportion to
  //w_i/u_i, of which planes with q>Q carry the fraction exp(-u_i*Q^2). The
  //fraction is then sum_i (w_i/u_i)*exp(-u_i*Q^2)/sum_i (w_i/u_i) with
  //Q=2pi/dcutoff. With anisotropic displacements, u_i is the msd along q
  //(depending on the site), and both sums are averaged over the directions
  //of q. Returns kInfinity if no atom scatters coherently:
  double dcutoffForOmittedBraggFraction( const AtomInfoList&, double eps );

  //The fraction itself, for a given dcutoff (0 if no atom scatters
  //coherently):
  double omittedBraggFraction( const AtomInfoList&, double dcutoff );

  //Automatic dcutoff for a crystal and elaslux level (cf. NCElasCfg.hh): the
  //lowest value within the soft limits, or a lower one if needed for the
  //estimated omitted Bragg fraction to stay below 0.8 times the part of the
  //allowed one left by the |F|^2 cut (0.8 being a margin for the precision of
  //the estimate), but never below dcutoff_min or
  //outside the hard limits. A warning is emitted if the hard limits prevent
  //this. The result is rounded to 3 significant digits, and always below
  //dcutoffup:
  double selectDCutoff( const StructureInfo&, const AtomInfoList&,
                        int elaslux, double dcutoffup = kInfinity );

}

#endif
