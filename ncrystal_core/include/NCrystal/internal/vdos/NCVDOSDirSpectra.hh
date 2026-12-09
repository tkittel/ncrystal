#ifndef NCrystal_VDOSDirSpectra_hh
#define NCrystal_VDOSDirSpectra_hh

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

#include "NCrystal/interfaces/NCSABData.hh"

namespace NCRYSTAL_NAMESPACE {

  namespace VDOS {

    class DisplacementShapes;

    ////////////////////////////////////////////////////////////////////////////
    // Phonon spectra of atoms with anisotropic displacement tensors.         //
    //                                                                        //
    // A kernel S(alpha,beta) is made from one phonon spectrum. If the sites  //
    // of an atom have anisotropic displacement tensors, the vibrations seen  //
    // by a momentum transfer Q depend on the orientation of Q relative to    //
    // the principal axes of the tensor of the site. The kernel of the atom   //
    // in a powder is then a powder average: for each site, a weighted sum of //
    // the kernels of the spectra seen at a few orientations (the quadrature  //
    // points of createPowderAveragePoints in NCVDOSAniso.hh).                //
    //                                                                        //
    // Each principal axis i of a tensor has a spectrum of its own, rho_i.    //
    // The spectrum seen at an orientation is the sum of (Q_i/|Q|)^2*rho_i    //
    // over the axes, and the plain average (rho_1+rho_2+rho_3)/3 is the      //
    // directionally averaged spectrum. NCMAT data hold only that average for //
    // an atom, plus the tensors of its sites. The eigenvalues of a tensor    //
    // tell how the mean squared displacement (msd) differs between its axes: //
    // the relative msd of axis i, i.e. its msd divided by that of the        //
    // averaged spectrum, is eigenvalue i divided by the mean of the three. A //
    // tensor is isotropic, uniaxial or triaxial if three, two or none of its //
    // eigenvalues are equal.                                                 //
    //                                                                        //
    // The axis spectra can not be uniquely derived from the averaged         //
    // spectrum and the tensors, so the functions in this file rely on the    //
    // following models.                                                      //
    //                                                                        //
    // Model 1, axes of one site (splitSpectrumAmongAxes): softer axes        //
    // (larger msd) hold more of the low-energy modes. The softest axis holds //
    // a constant share of the modes below some energy and none above, with   //
    // the share and the energy fixed by its normalisation and its msd. For a //
    // triaxial tensor the middle axis then gets such a share of what is      //
    // left. The stiffest axis gets the rest. Axes with equal eigenvalues get //
    // equal spectra. For a site with two equal eigenvalues, the averaged     //
    // spectrum of one Debye spectrum per axis is split into exactly those    //
    // spectra.                                                               //
    //                                                                        //
    // Model 2, powder average of an atom with each site treated by itself    //
    // (createDirectionalSpectra with npoints_triaxial set): the axis spectra //
    // of each site are those of model 1, and the powder average is evaluated //
    // with separate points for each site. The cost thus grows with the       //
    // number of sites with different tensors.                                //
    //                                                                        //
    // Model 3, powder average of an atom with all sites treated together     //
    // (createDirectionalSpectra with npoints_triaxial not set): the spectrum //
    // seen at an orientation depends only on the relative msd lambda there,  //
    // as rho(E)*(1+(lambda-1)*t(E)) with rho(E) the averaged spectrum, and   //
    // the powder average is a sum over at most three values of lambda (the   //
    // nodes of createRelativeMsdRule in NCVDOSAniso.hh). t(E) follows from   //
    // the softest axis of any site, which holds a constant share of the      //
    // modes below some energy and none above. Model 3 is cheaper than model  //
    // 2, but less accurate for triaxial tensors and for sites with different //
    // tensors. The two are the same if all sites have the same uniaxial      //
    // tensor.                                                                //
    //                                                                        //
    // Tensors out of reach, in all three models: a tensor can be more        //
    // anisotropic than the averaged spectrum allows, with too few low-energy //
    // modes for the msd of an axis. It happens for strongly anisotropic      //
    // tensors at low temperatures, and the tensor is then said to be "out of //
    // reach". The axis gets all modes still available to it, up to the       //
    // energy where it is normalised, and the msd values of the axes end up   //
    // closer to each other than the tensor asks for.                         //
    ////////////////////////////////////////////////////////////////////////////

    //The spectra of the three axes of a site:
    struct AxisSpectra {
      //The spectrum of axis i, on the energy grid of the averaged spectrum:
      std::array<VectD,3> density;
      //The relative msd which the spectrum of axis i has (the one the tensor
      //asks for, unless the tensor is out of reach):
      std::array<double,3> relativeMsd;
    };

    //Splits the averaged spectrum of a site into the spectra of the three
    //axes of its tensor, with model 1 (see the top of this file). No warning
    //is emitted if the tensor is out of reach: relativeMsd of the result
    //then holds the values which were reached.
    AxisSpectra
    splitSpectrumAmongAxes( const VDOSData& averaged_spectrum,
                            const UijShape& shape_of_tensor );

    //The spectra and weights of the powder average of an atom: one kernel is
    //to be made per entry, and the kernels summed with the weights.
    struct DirectionalSpectra final {
      struct Entry final : private MoveOnly {
        double weight;//the weights of all entries sum to 1
        //The relative msd at the orientation of the entry, as the tensors
        //ask for it (the spectrum has another if a tensor is out of reach):
        double relativeMsd;
        VDOSData vdos;
        Entry( double w, double r, VDOSData&& v )
          : weight( w ), relativeMsd( r ), vdos( std::move( v ) ) {}
      };
      std::vector<Entry> entries;//sorted by relativeMsd
      //The ratio of the largest to the smallest msd of the axes of a site,
      //as its tensor asks for it and as the spectra have it. The two differ
      //if a tensor is out of reach, and then hold the values of the site
      //where they differ most (else those of the most anisotropic site):
      double msdRatioAsked = 1.0, msdRatioUsed = 1.0;
      //Takes over the ratios of a site if they differ more than the present
      //ones (or as much, with a larger ratio asked for):
      void updateMsdRatios( double asked, double used )
      {
        const double a = used * msdRatioAsked, b = msdRatioUsed * asked;
        if ( a < b || ( a == b && asked > msdRatioAsked ) ) {
          msdRatioAsked = asked;
          msdRatioUsed = used;
        }
      }
    };

    //Creates the spectra and weights of the powder average of an atom. If
    //npoints_triaxial is set (3, 6 or 25), model 2 is applied: each site is
    //treated by itself and gives 1 entry if its tensor is isotropic, 3 if it
    //is uniaxial and npoints_triaxial if it is triaxial. If it is not set,
    //model 3 is applied: all sites are treated together, giving at most 3
    //entries.
    DirectionalSpectra
    createDirectionalSpectra( const VDOSData& averaged_spectrum,
                              const DisplacementShapes& tensors_of_sites,
                              Optional<unsigned> npoints_triaxial );

  }
}

#endif
