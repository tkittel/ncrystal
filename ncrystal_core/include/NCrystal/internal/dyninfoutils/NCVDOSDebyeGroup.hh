#ifndef NCrystal_VDOSDebyeGroup_hh
#define NCrystal_VDOSDebyeGroup_hh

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

#include "NCrystal/internal/sab/NCSABExtended.hh"
#include "NCrystal/internal/vdos/NCVDOSLux.hh"
#include "NCrystal/internal/vdos/NCVDOSCache.hh"
#include "NCrystal/internal/vdos/NCVDOSDebyeSglPhSampler.hh"

namespace NCRYSTAL_NAMESPACE {

  namespace DynInfoUtils {

    //Grouped treatment of VDOSDebye @DYNINFO entries: at vdoslux 0-5 (cf.
    //VDOSLux::allowGrouping), all entries with the same mass and temperature
    //form a group, with exact cross sections (sum of VDOSDebyeXS tables) and
    //samplings from a few Debye models. The entries are split into clusters
    //with similar msd values, and each cluster is sampled by a Debye model
    //(phonon expansion) with their mean msd. This keeps initialisation time
    //and memory usage in check for materials with many entries. Entries with
    //anisotropic displacements first become one entry per axis (see
    //splitEntries), with cross sections which are not exact
    //(createVDOSDebyeAxesXS).
    //
    //FIXME: The cross sections of the grouped treatment (VDOSDebyeXS) and of
    //the phonon expansions (vdoslux=6 and 100-106) differ by up to ~2e-3, so
    //changing vdoslux between 5 and 6 gives such jumps. More accurate
    //expansions would remove them.

    //A VDOSDebye entry with its scale (fraction times bound cross section,
    //possibly relative to that of other entries), and its shapes if it has
    //anisotropic displacements (the model of NCVDOSDebyeAniso.hh):
    struct DebyeTempAndScale {
      double scale;
      DebyeTemperature debyeTemperature;
      Optional<VDOS::DisplacementShapesPtr> shapes = NullOpt;
    };

    class VDOSDebyeGroupData final : private MoveOnly {
    public:

      //Data for a group of VDOSDebye entries with the same temperature and
      //mass, with scales normalised to a sum of 1. Cross sections are thus
      //per unit summed scale (in barn for a bound cross section of 1 barn).

      //Tolerance on the spread of log(msd) values within the clusters (see
      //clusterEntries), for a group with neff effective entries:
      //T*max(0,1-3/neff)^2, with T=0.6, 0.4, 0.25, 0.16, 0.1, 0.06
      //at vdoslux 0-5. Groups with few entries thus keep them apart (cheap),
      //while those with many (costly) are clustered more coarsely,
      //continuously in the inputs (a tiny entry changes neff very little).
      //Cross sections are exact, so this only concerns sampled
      //distributions:
      static double tolerance( VDOS::VDOSLux, double neff );

      //Whether all clusters get vdoslux and knllux two levels lower (never
      //below 1, and 0 stays 0): for neff>3, i.e. when grouping is in effect
      //(clustering is about as imprecise as the lower levels). This jumps at
      //neff=3, but by little (distributions at levels L and L-2 differ by
      //~1e-3). Since neff<=n, groups with n<=3 entries thus get neither
      //merging (except of equal msd values) nor lowering, i.e. are sampled
      //like without grouping:
      static bool lowersLevels( double neff );

      //Effective number of entries, (sum of scales)^2/(sum of scales^2):
      using VecEntries = std::vector<DebyeTempAndScale>;
      static double effectiveNumberOfEntries( const VecEntries& );

      //Entries with shapes are split into one entry per axis of their model
      //(createDebyeAxes, the scale split by the axis weights). This function
      //returns the split entries (others are kept), whose effective number
      //decides lowersLevels:
      static VecEntries splitEntries( const VecEntries&, Temperature,
                                      AtomMass );

      //Clusters of entries (as indices into the input) with contiguous
      //log(msd) values (no cuts between equal values): the fewest clusters
      //with E <= tolerance^2 * sum(scale), where E = sum of
      //scale*(log(msd)-cluster mean)^2, and for that number the lowest E
      //(found by dynamic programming in O(k*n^2) for k clusters and n
      //entries). Clusters are sorted by decreasing summed scale (ties: lowest
      //msd first), their entries by increasing msd (ties: input order):
      static std::vector<std::vector<std::size_t>>
      clusterEntries( const VecEntries&, Temperature, AtomMass,
                      double tolerance );

      //A cluster of entries with its Debye model:
      struct Cluster {
        std::size_t n;//number of entries (after splitEntries)
        double scale;//summed scale of its entries
        DebyeTemperature debyeTemperature;//from their mean msd
        //Summed cross sections of its entries (thinned table, within ~5e-5
        //of the exact sum), absent if there is only one cluster (then equal
        //to xs()):
        Optional<IsoXSEvaluator> xs;
        shared_obj<const SAB::SABExtended> sabext;//(SupportXS::NO)
      };

      //Groups with entries with shapes are sampled by parts, from their
      //cross sections (createVDOSDebyeAxesXS): the one-phonon part of each
      //axis of each such entry (VDOSDebyeSglPhSampler, with the Debye-Waller
      //terms of the cross sections), the multi-phonon parts of their
      //directions as clusters of isotropic Debye models (kernels without the
      //one-phonon order, the fitted multi-phonon correction going into
      //their weights), and the entries without shapes as the clusters above.
      //A part is picked in proportion to its cross section: for energies in
      //[1e-6,100] eV by rejection, from upper bounds of the cross sections
      //of the parts over the cells of a grid with kPartsPerDecade energies
      //per decade (the maximum over 17 points in the cell plus 2%), else by
      //evaluating all of them. The parts are the clusters above, the
      //multi-phonon block (within which a cluster is picked by its cross
      //section) and the one-phonon parts:
      struct PartsSampling {
        static constexpr unsigned kPartsPerDecade = 20;
        std::vector<Cluster> multiPhononClusters;
        //All multi-phonon parts (with the fitted correction):
        Optional<IsoXSEvaluator> multiPhononXS;
        std::vector<VDOS::VDOSDebyeSglPhSampler> onePhonon;
        std::vector<IsoXSEvaluator> onePhononXS;
        //Cumulative upper bounds of the cross sections of the parts
        //(clusters(), the multi-phonon block, onePhonon), per grid cell:
        VectD cumulBound;
        std::size_t nParts;
      };

      VDOSDebyeGroupData( Temperature, AtomMass, std::size_t nentries,
                          PairDD debyeTempRange, IsoXSTable,
                          std::vector<Cluster>,
                          std::unique_ptr<const PartsSampling> = nullptr );

      Temperature temperature() const noexcept { return m_temp; }
      AtomMass mass() const noexcept { return m_mass; }
      //Number of entries (before splitEntries), and the range of the Debye
      //temperatures (after it):
      std::size_t nEntries() const noexcept { return m_n; }
      PairDD debyeTempRange() const noexcept { return m_tdrange; }

      //Cross sections of all entries (the sum of those of the clusters):
      const IsoXSEvaluator& xs() const noexcept { return m_xs; }

      //Sorted by decreasing scale (for groups sampled by parts: those of the
      //entries without shapes, possibly none, always with xs):
      const std::vector<Cluster>& clusters() const noexcept { return m_clusters; }

      //For groups sampled by parts, else nullptr:
      const PartsSampling* partsSampling() const noexcept { return m_parts.get(); }

      //Sample with a cluster picked in proportion to its cross section (no
      //random number is used for the picking with a single cluster), or a
      //part for groups sampled by parts:
      ScatterOutcomeIsotropic sampleScatter( RNG&, NeutronEnergy ) const;

    private:
      Temperature m_temp;
      AtomMass m_mass;
      std::size_t m_n;
      PairDD m_tdrange;
      IsoXSEvaluator m_xs;
      std::vector<Cluster> m_clusters;
      std::unique_ptr<const PartsSampling> m_parts;
    };

    //Creates (or fetches from a cache, cleared by clearCaches) the data for
    //entries with the given temperature and mass. Scales must be positive,
    //and only their ratios matter. Requires vdoslux.allowGrouping() and
    //knllux!=-1. Throws CalcError where VDOSDebyeXS does not support the mass
    //or temperature. Independent work is done as FactoryJobs:
    shared_obj<const VDOSDebyeGroupData>
    createVDOSDebyeGroupData( std::vector<DebyeTempAndScale>, Temperature,
                              AtomMass, VDOS::VDOSLux, int knllux );
  }
}

#endif
