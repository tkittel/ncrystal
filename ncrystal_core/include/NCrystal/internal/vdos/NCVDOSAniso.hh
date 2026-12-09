#ifndef NCrystal_VDOSAniso_hh
#define NCrystal_VDOSAniso_hh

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

#include "NCrystal/core/NCTypes.hh"
#include "NCrystal/internal/utils/NCSpan.hh"
#include "NCrystal/internal/utils/NCTinyVector.hh"
#include "NCrystal/internal/vdos/NCVDOSCfg.hh"
#include "NCrystal/interfaces/NCInfoTypes.hh"

namespace NCRYSTAL_NAMESPACE {

  namespace VDOS {

    //Displacement shapes of the sites of an element: a list of weights and
    //shapes (UijShape: the eigenvalues of U/Ueq). Entries with equal
    //eigenvalues are merged and the list is sorted, so the result does not
    //depend on the input order. Isotropic entries all merge into one.
    //Eigenvalues differing by less than 1e-10 (relative) are made equal.
    //Throws BadInput for invalid weights or shapes (UijShape::validate).
    class DisplacementShapes final : private MoveOnly {
    public:
      struct Entry { double weight; UijShape l; };
      explicit DisplacementShapes( std::vector<Entry> );
      bool isotropic() const;
      Span<const Entry> entries() const { return m_entries; }
    private:
      std::vector<Entry> m_entries;
    };

    //The displacement shapes of the sites of an atom (eigenvalues of the
    //Cartesian displacement tensors, weighted by the site multiplicities), or
    //NullOpt if there are no anisotropic displacements (no uij, or all
    //sites isotropic):
    Optional<DisplacementShapes> extractDisplacementShapes( const AtomInfo& );

    //A nearly isotropic displacement tensor can be taken as isotropic in
    //inelastic scattering, which saves expansions (or grouped Debye tables).
    //The largest relative change of the inelastic cross section this causes
    //(where it is above 1e-3 of the bound one) is about K times the variance
    //of the relative msd over orientations, (2/15)*sum_i(l_i-1)^2:
    double calcRelativeMsdVariance( const UijShape& );

    //The factor K above, at T/TDebye, for an atom with its spectrum given as a
    //VDOS (TDebye then being the Debye temperature with the msd of the
    //spectrum) or by the Debye model. For a VDOS, it is tabulated from phonon
    //expansions over masses 1-56 (neutron masses), T/TDebye 0.01-1 and
    //eigenvalue ratios 1.05-5, taking the largest value of a Debye-shaped and
    //a two-peak spectrum, times a safety factor (2 below 5 neutron masses,
    //where K depends most on the spectrum, else 1.3). For the Debye model
    //(grouped Debye tables), the mass is not used: the table holds the largest
    //value over those masses, times 1.3, so it is conservative for heavy
    //atoms. Beyond the tabulated ranges the value at the nearest end is used
    //(K changes little there):
    double calcIsotropyErrorFactor( AtomMass, double t_over_tdebye,
                                    bool debye_model );

    //The shapes, with those of the sites for which error_factor times
    //calcRelativeMsdVariance is below threshold made isotropic. NullOpt if
    //all are then isotropic:
    Optional<DisplacementShapes>
    snapNearlyIsotropicShapes( const DisplacementShapes&, double error_factor,
                               double threshold );

    //Creates a quadrature rule for averages over the directions of the shapes
    //(and over the shapes, by weight): at most n nodes (lambda_k,p_k), sorted,
    //with sum(p_k)=1 and sum(p_k*h(lambda_k)) the average of h(lambda), where
    //lambda=sum_i(l_i*n_i^2) is the relative msd (the msd divided by its
    //direction average) along the direction (n_1,n_2,n_3). Exact for
    //polynomials h of degree below 2n (a Gauss rule, n in 1..8). Isotropic
    //shapes give the single node (1,1). If axis is set, each direction is
    //weighted by the sum of n_i^2 over the principal axes i (of all shapes)
    //with that eigenvalue, which at least one axis must have.
    std::vector<PairDD>
    createRelativeMsdRule( const DisplacementShapes&, unsigned n,
                           Optional<double> axis = NullOpt );

    //An atom with an anisotropic displacement tensor has a scattering
    //function S(Q,omega) which, for a momentum transfer Q of a given size
    //|Q|, depends on the orientation of Q relative to the principal axes of
    //the tensor. In a powder all orientations occur, and what is observed is
    //the powder average of S: the integral of S over all orientations of Q,
    //divided by the solid angle 4pi. With Q_i the component of Q along
    //principal axis i (i=1,2,3), S only depends on the orientation through
    //the three fractions (Q_i/|Q|)^2. The integral can then be approximated
    //by a weighted sum of S at a few orientations (a quadrature rule, with
    //the orientations placed for the highest order as in Gauss-Legendre
    //quadrature).

    //One orientation of such a sum: its weight, and its three fractions
    //(Q_i/|Q|)^2, which sum to 1.
    struct PowderAveragePoint {
      double weight;
      std::array<double,3> q2fractions;
    };

    //Creates the points of the sum for a tensor of the shape passed in
    //(q2fractions[i] belongs to its eigenvalue i). The weights sum to 1, so the
    //powder average of S is estimated as the sum over the points of weight
    //times S at q2fractions. This is exact if S is a polynomial of low enough
    //order in the fractions:
    //  isotropic (all eigenvalues equal): 1 point, exact for any S
    //  uniaxial (two equal)             : 3 points, exact to 5th order in the
    //                                     fraction of the unique axis
    //  triaxial (all different)         : npoints_triaxial (3, 6 or 25)
    //                                     points, exact to 2nd or 4th order
    //                                     (3 or 6), or the 5x5 product of
    //                                     Gauss-Legendre rules in the polar
    //                                     cosine and the azimuth (25)
    using PowderAveragePoints = TinyVector<PowderAveragePoint,25>;
    PowderAveragePoints
    createPowderAveragePoints( const UijShape& shape_of_tensor,
                               unsigned npoints_triaxial );

    //Interval where f(x) = x^n*exp(-x) is above eps*fpeak, with the ends found
    //to a relative precision of accuracy (in [1e-13,1e-5]). The interval may
    //be slightly wider than needed, never narrower.
    PairDD rangeXNexpMX( unsigned n, double eps, double accuracy );

    //Interval of x outside of which the phonon order n (n>=1) weight of each
    //of the given displacement shapes is below eps times its own peak value
    //(i.e. the union of the intervals of the individual shapes). The
    //interval may be slightly wider than needed, never narrower. Its ends
    //are found to a relative precision of accuracy (in [1e-13,1e-5]).
    PairDD rangeOfOrder( const DisplacementShapes&, unsigned n, double eps,
                         double accuracy );

    //Phonon order weights of a uniaxial shape at one x>0: out[n-1] is set to
    //fbar(x,n) for n=1..out.size(), fbar(x,n) being the direction average of
    //f(x*lambda,n), f(t,n)=exp(-t)t^n/n!, with lambda=lp in a plane and lz
    //along the axis. The relative precision is ~1e-12 (values below ~1e-300
    //underflow to 0). The work object only avoids reallocations.
    struct UniaxialWeightsWork {
      VectD ipiv, rhs, smant;
      std::vector<int> sexp;
    };
    void uniaxialOrderWeights( double x, double lp, double lz, Span<double> out,
                               UniaxialWeightsWork& );

    //Phonon order weights fbar(x,n) for n=1..out.size() at one x>0, as
    //uniaxialOrderWeights, but for any shape l (eigenvalues of U/Ueq as in
    //DisplacementShapes::Entry). Triaxial shapes average the uniaxial weights
    //over the azimuthal angle (same relative precision, ~1e-12).
    void shapeOrderWeights( double x, const UijShape& l,
                            Span<double> out, UniaxialWeightsWork& );

    //FIXME: AlphaWeights, and rangeOfOrder, uniaxialOrderWeights and
    //shapeOrderWeights which serve it, are no longer used when kernels are
    //made (createDirectionalSpectra replaced them). Decide on their removal,
    //and if they are kept, rename the three functions to start with a verb.

    //Phonon order weights of an element with the given shapes, for the S
    //table: for order n=1..norders, the weight-averaged fbar(x,n) of the
    //shapes at the points x_vals (increasing, >=0), but only inside the
    //x-range of the order (rangeOfOrder for cfg.relcontriblvl times
    //cfg.fill_cut_factor, or cfg.fill_cut_factor_g12 for orders 1 and 2), and
    //zero outside.
    class AlphaWeights final : private MoveOnly {
    public:
      AlphaWeights( const DisplacementShapes&, Span<const double> x_vals,
                    unsigned norders, const Cfg& );

      //Points [ibegin,iend) inside the range of order n, with the weights
      //values[i-ibegin]:
      struct Window {
        std::size_t ibegin, iend;
        Span<const double> values;
      };
      Window window( unsigned n ) const;

    private:
      std::vector<std::size_t> m_ib, m_ie, m_offset;
      VectD m_data;
    };

  }
}

#endif
