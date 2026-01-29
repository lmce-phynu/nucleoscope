#ifndef SLATERSTATE_H
#define SLATERSTATE_H

#include<armadillo>

#include "defines.h"
#include "space.h"
#include "configuration.h"
#include "state.h"

// -----------------------------------------------------------------------------
/** \brief A tensor product of neutrons and protons Slater states
 * 
 * The single particle states are discretized on a regular mesh for space
 * Convention for spins:
 * ispin = 0 => spin up
 * ispin = 1 => spin down
 */
class SlaterProduct: public State
{
  public:
    SlaterProduct(PtrS<Space> space);
    SlaterProduct(int N, int Z, std::string dir);

    void calcRho(arma::vec& rho, IsoType type=IsoType::ISOSCALAR);

    int getN();
    int getZ();
    void calcMn(const Configuration& config, arma::cx_mat& M);
    void calcMp(const Configuration& config, arma::cx_mat& M);
    arma::cx_rowvec calcMnRow(const Configuration& config, int i);
    arma::cx_rowvec calcMpRow(const Configuration& config, int i);

    /// wavFunctions_(i, ispin, k) = value of the wavefunction i for spin ispin at point k
    arma::cx_cube neutronWaveFunctions_;
    /// wavFunctions_(i, ispin, k) = value of the wavefunction i for spin ispin at point k
    arma::cx_cube protonWaveFunctions_;
};

#endif
