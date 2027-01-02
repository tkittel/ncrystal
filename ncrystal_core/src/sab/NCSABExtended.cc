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
#include "NCrystal/internal/utils/NCSpline.hh"
#include "NCrystal/internal/phys_utils/NCKinUtils.hh"
namespace NC = NCrystal;
namespace NCS = NCrystal::SAB;

namespace NCRYSTAL_NAMESPACE {
  namespace SAB {
    namespace {
      inline double sIntegralFromXS( CrossSect xs,
                                     NeutronEnergy ekin,
                                     double invkT )
      {
        return xs.dbl() * ekin.dbl() * 4.0 * invkT;
      }

      //The processor's cross section up to Emax, and above it k/E plus the
      //extender's cross section, where k matches the two at Emax:
      //
      //  Sint(E) = Sint_table(Emax) - Sint_extender(Emax) + Sint_extender(E)
      //
      //which with xs=[kT/(4E)]*Sint gives xs(E) = k/E + xs_extender(E), with
      //k = Emax*(xs_table(Emax)-xs_extender(Emax)). Above Emax, e*xs is fitted
      //with cubics (to 1e-10) up to where the extender reaches its high-energy
      //form B+A/E, giving the tail B+(A+k)/E:
      IsoXSTable tabulateSABExtended( const SABProcessor& p,
                                      const SAB::SABExtender& ext )
      {
        auto t = p.createXSTabulation();
        const auto emaxInfo = p.getEMaxInfo();
        const double emax = emaxInfo.ekin.dbl();
        nc_assert_always( t.E.back() == emax );
        const double k = emax * ( emaxInfo.crossSectionUnitSigmaBound.dbl()
                                  - ext.crossSection( emaxInfo.ekin ).dbl() );
        const auto highE = ext.highEForm();
        const double ehigh = highE.emin.dbl();
        if ( ehigh > emax ) {
          auto f = [&ext,k]( double e )
          {
            return k + e * ext.crossSection( NeutronEnergy{ e } ).dbl();
          };
          constexpr double tol = 1e-10;
          const auto fit = fitPiecewiseCubic( f, emax, ehigh, tol );
          nc_assert_always( fit.x.front() == emax && fit.x.size() >= 2 );
          //The processor part has no P part (empty p), the extender part no
          //Q part:
          t.E.insert( t.E.end(), std::next( fit.x.begin() ), fit.x.end() );
          t.p.assign( t.q.size(), 0.0 );
          t.p.insert( t.p.end(), fit.c.begin(), fit.c.end() );
          t.q.resize( t.p.size(), 0.0 );
        }
        t.tail[2] = highE.A + k;
        t.tail[3] = highE.B;
        return t;
      }

    }
  }
}


NCS::SABExtended::SABExtended( shared_obj<const SABProcessor> p,
                               shared_obj<const SAB::SABExtender> e,
                               SupportXS supportxs )
  : m_p( std::move(p) ),
    m_e( std::move(e) ),
    m_kT( m_p->kT() ),
    m_invkT( 1.0 / m_kT )
{
  if ( supportxs == SupportXS::YES ) {
    m_xs.emplace( tabulateSABExtended( *m_p, *m_e ) );
    m_xsBreakpoints = { m_xs.value().table().E.front(),
                        m_p->getEMaxInfo().ekin.dbl() };
  }
  nc_assert(!m_p->getEDivKTGrid().empty());
  nc_assert(!m_p->getPhaseSpaceIntegralAtGrid().empty());
  auto emaxInfo = m_p->getEMaxInfo();
  m_emax = emaxInfo.ekin;
  //Initialise constants needed for high-E sampling (see scatABHighE):
  const auto extenderXS_emax = m_e->crossSection(m_emax);
  m_extSAtEmax = sIntegralFromXS( extenderXS_emax, m_emax, m_invkT );
  m_tableSAtEmax = emaxInfo.phaseSpaceIntegral;
}

NC::PairDD NCS::SABExtended::scatABHighE( RNG& rng, NeutronEnergy ekin ) const
{
  //Sample (alpha,beta) for ekin>m_emax. Inside the kinematic curve
  //corresponding to E=m_emax, S(alpha,beta) is given by the tabulated kernel
  //(captured in the SABProcessor), and outside the curve it is modelled by the
  //S(alpha,beta) values represented by the SABExtender.

  nc_assert( ekin >= m_emax );

  //////////////////////////////////////////////////////////////////////////
  // First a little safeguard to prevent long tails in sampling times of  //
  // events just above emax.                                              //
  //////////////////////////////////////////////////////////////////////////

  //Safe-guard against evens at emax+epsilion needing O(1/epsilon) free gas
  //sampling attempts in the rare case where the event should fall outside the
  //emax boundary. This is on average a small O(10%) slowdown for events with
  //ekin in [emax,1*1,emax], but this is preferable to having rare events with
  //truly abysmal efficiency.

  const NeutronEnergy near_emax{ m_emax.dbl() * 1.1};//1.1 => slowdown is
                                                     //O(10%), but tail events
                                                     //are kept at
                                                     //O(1/(1.1-1))=O(10)
                                                     //samplings.
  if ( ekin < near_emax ) {
    const double four_E_div_kT = 4.0 * ekin.dbl() * m_invkT;
#  ifndef NDEBUG
    int nloop = 0;
#  endif
    while ( true ) {
      nc_assert( nloop++ < 1000 );
      auto ab = scatABHighE( rng, near_emax );
      if ( ncsquare( ab.first - ab.second ) <= four_E_div_kT*ab.first )
        return ab;
    }
  }

  //Ok, we are well above emax:
  nc_assert( ekin.dbl() >= near_emax.dbl() );

  /////////////////////////////////////////////////////////////////////////
  // Figure out and do a random choice against the probability of        //
  // sampling (alpha,beta) point inside the E=m_emax kinematic boundary. //
  // This probability is given by comparing the relative S-integrals     //
  // (which are proportional to sigma(E)*E).                             //
  /////////////////////////////////////////////////////////////////////////

  {
    //xs = sigma_bound * sintegral / 4E, so with sigma_bound==1barn (as we
    //require here), we get sintegral = 4*E*xs
    const double extS = sIntegralFromXS(m_e->crossSection(ekin), ekin, m_invkT);
    nc_assert( extS >= m_extSAtEmax );
    const double extContrib = (extS - m_extSAtEmax);
    if ( rng() * ( m_tableSAtEmax+extContrib) <= m_tableSAtEmax ) {
      //results end up in central region, covered by the SABProcessor:
      auto ab = m_p->sampleScatterAlphaBeta( rng, m_emax );
      return { ab.alpha, ab.beta };
    }
  }

  //////////////////////////////////////////////////////////////////////////
  // Ok, we need to sample with the SABExtender, and only accepts results //
  // not within the m_emax phasespace.                                    //
  //////////////////////////////////////////////////////////////////////////

#ifndef NDEBUG
  int nloop2(0);
#endif
  const double fouremax_div_kT = 4*m_emax.dbl()*m_invkT;
  while ( true ) {
    nc_assert(nloop2++<1000);
    auto ab = m_e->sampleAlphaBeta(rng,ekin);
    if ( !( ncsquare( ab.first - ab.second ) < fouremax_div_kT*ab.first ) )
      return ab;
  }
}

void NCS::SABExtended::checkXSSupport() const
{
  if ( !m_xs.has_value() )
    NCRYSTAL_THROW(BadInput,"SABExtended created without cross section"
                   " support (SupportXS::NO)");
}

const NC::IsoXSEvaluator& NCS::SABExtended::xsEvaluator() const
{
  checkXSSupport();
  return m_xs.value();
}

const NC::VectD& NCS::SABExtended::xsBreakpoints() const
{
  checkXSSupport();
  return m_xsBreakpoints;
}

NC::ScatterOutcomeIsotropic
NCS::SABExtended::sampleScatter( RNG& rng, NeutronEnergy ekin ) const
{
  auto ab = sampleScatterAlphaBeta( rng, ekin );

  constexpr EDivKT floorEDivKT{ SABProcessor::lowEFloorEDivKT };
  auto r = convertABToDeltaEMuWithIsotropicFallback( ab.first, ab.second,
                                                     ekin, m_kT, rng,
                                                     floorEDivKT );
  return { NeutronEnergy{ ncmax( 0.0, ekin.dbl() + r.deltaE ) },
           CosineScatAngle{ r.mu } };
 }

NC::shared_obj<const NC::SAB::SABExtended>
NC::SAB::
SABExtended::createWithFGExtender( shared_obj<const SABProcessor> processor,
                                   SupportXS supportxs )
{
  //fixme: inconsistent namespaces
  auto sab = processor->sabDataPtr();
  auto ext = makeSO<SAB::SABFGExtender>( sab->temperature(),
                                         sab->elementMassAMU(),
                                         SigmaBound{1.0} );
  return makeSO<SAB::SABExtended>( std::move(processor), std::move(ext),
                                   supportxs );
}


NC::shared_obj<const NC::SAB::SABExtended>
NC::SAB::
SABExtended::createWithSCTExtender( shared_obj<const SABProcessor> processor,
                                    Temperature teff,
                                    const SABCfg::Cfg& cfg,
                                    SupportXS supportxs )
{
  auto sab = processor->sabDataPtr();
  auto ext = makeSO<SAB::SABSCTExtender>( sab->temperature(), teff,
                                          sab->elementMassAMU(),
                                          SigmaBound{1.0},
                                          cfg.sct_table_npts );
  return makeSO<SAB::SABExtended>( std::move(processor),
                                   std::move(ext), supportxs );
}

NC::shared_obj<const NC::SAB::SABExtended>
NC::SAB::
SABExtended::createWithFGExtender( const SABCfg::Cfg& cfg,
                                   shared_obj<const SABData> sab,
                                   std::shared_ptr<const VectD> egrid,
                                   SupportXS supportxs )
{
  return
    createWithFGExtender( makeSO<SAB::SABProcessor>( cfg,
                                                     std::move(sab),
                                                     std::move(egrid) ),
                          supportxs );
}

NC::shared_obj<const NC::SAB::SABExtended>
NC::SAB::
SABExtended::create( const SABCfg::Cfg& cfg,
                     shared_obj<const SABData> sab,
                     Optional<Temperature> teff,
                     std::shared_ptr<const VectD> egrid,
                     SupportXS supportxs )
{
  const bool has_teff = ( teff.has_value()
                          && teff.value() != sab->temperature() );
  auto processor = makeSO<SAB::SABProcessor>( cfg,
                                              std::move(sab),
                                              std::move(egrid) );
  if ( cfg.extender_model == SABCfg::ExtenderModel::SCT && has_teff )
    return createWithSCTExtender( std::move(processor),
                                  teff.value(), cfg, supportxs );
  return createWithFGExtender( std::move(processor), supportxs );
}
