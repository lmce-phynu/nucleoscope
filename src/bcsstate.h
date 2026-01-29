#ifndef BCSSTATE_H
#define BCSSTATE_H

#include <array>

#include<armadillo>

#include "defines.h"
#include "strtools.h"
#include "space.h"
#include "configuration.h"
#include "state.h"

class PBCSState;

// -----------------------------------------------------------------------------
/** \brief A tensor product of neutrons and protons BCS states
 * 
 * The single particle states are discretized on a regular mesh for space
 * Convention for spins:
 * ispin = 0 => spin up
 * ispin = 1 => spin down
 */
class BCSProduct: public State
{
  public:
    BCSProduct(PtrS<Space> space, Interpolation interp);

    Interpolation getInterpolation();

    void calcRho(arma::vec& rho, IsoType type=IsoType::ISOSCALAR);
    void calcDerivatives();

    arma::cx_vec calcPhiN(double x,
                          double y,
                          double z, 
                          int s,
                          arma::vec basis=arma::zeros(0));

    arma::cx_vec calcPhiBarN(double x,
                             double y,
                             double z, 
                             int s,
                             arma::vec basis=arma::zeros(0));

    arma::cx_vec calcPhiP(double x,
                          double y,
                          double z, 
                          int s,
                          arma::vec basis=arma::zeros(0));

    arma::cx_vec calcPhiBarP(double x,
                             double y,
                             double z, 
                             int s,
                             arma::vec basis=arma::zeros(0));

    /// Neutron u
    arma::vec un_;
    /// Neutron v
    arma::vec vn_;
    /// Proton u
    arma::vec up_;
    /// Proton v
    arma::vec vp_;
    /// wavFunctions_(ir, ispin, k) = value of the wavefunction k for spin ispin at point ir
    arma::cx_cube nWaves_;
    /// wavFunctions_(ir, ispin, k) = value of the wavefunction bar(k) for spin ispin at point ir
    arma::cx_cube nWavesBar_;
    /// wavFunctions_(ir, ispin, k) = value of the wavefunction k for spin ispin at point ir
    arma::cx_cube pWaves_;
    /// wavFunctions_(ir, ispin, k) = value of the wavefunction bar(k) for spin ispin at point ir
    arma::cx_cube pWavesBar_;
    /// Interpolation scheme
    Interpolation interpolation_; 

    /// pWaveGradient_[axis](ir, ispin, k) = value of dphi/dxaxis(ir, ispin, k)
    std::array<arma::cx_cube, 3> nWavesGradient_;
    std::array<arma::cx_cube, 3> nWavesBarGradient_;
    std::array<arma::cx_cube, 3> pWavesGradient_;
    std::array<arma::cx_cube, 3> pWavesBarGradient_;
    
    friend class PBCSState;

  private:
    unsigned int calcCutoffId(arma::vec sortedV2, double cutoff);

    void calcPhiLagrangeFourier(const arma::cx_cube& waves, 
                                        double x,
                                        double y,
                                        double z, 
                                        int s,
                                        arma::cx_vec& phik,
                                        arma::vec basis=arma::zeros(0));

    void calcPhiConstant(const arma::cx_cube& waves, 
                                        double x,
                                        double y,
                                        double z, 
                                        int s,
                                        arma::cx_vec& phik);

    void calcPhiLinear(const arma::cx_cube& waves, 
                       const std::array<arma::cx_cube, 3>& wavesGradient,
                       double x,
                       double y,
                       double z, 
                       int s,
                       arma::cx_vec& phik);
};

#endif
