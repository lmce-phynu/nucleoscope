#ifndef PBCSSTATE_H
#define PBCSSTATE_H

#include<armadillo>

#include "defines.h"
#include "strtools.h"
#include "space.h"
#include "configuration.h"
#include "state.h"
#include "bcsstate.h"

// -----------------------------------------------------------------------------
/** \brief A tensor product of neutrons and protons BCS states projected on the good particle number (N and Z)
 *
 */
class PBCSProduct: public State
{
  public:
    PBCSProduct(PtrS<BCSProduct> state, int N, int Z, int nTheta=20);

    void   calcRho(arma::vec& rho, IsoType type=IsoType::ISOSCALAR);
    double calcProjectionNorm2(IsoType type=IsoType::ISOSCALAR);

    arma::cx_mat calcZMatN(const arma::cx_mat& Phi, const arma::cx_mat& PhiBar);
    arma::cx_mat calcZMatP(const arma::cx_mat& Phi, const arma::cx_mat& PhiBar);

    std::complex<double> calcZBarNij(const arma::cx_mat& Phi, 
                                     const arma::cx_mat& PhiBar,
                                     int i,
                                     int j);
    std::complex<double> calcZBarPij(const arma::cx_mat& Phi, 
                                     const arma::cx_mat& PhiBar,
                                     int i,
                                     int j);

    PtrS<BCSProduct> getBCSProduct();
    
  private:
    // BCS state used to generate the projection
    PtrS<BCSProduct> bcsState_;
    // Number of gauge angles to discretize the projector
    int nTheta_;
    // Number of neutrons
    int N_;
    // Number of protons
    int Z_;

    double calcProjectionNorm2(const arma::vec v, int nParticles);

    void addRho(const arma::vec& v,
                 int nParticles, 
                 arma::cx_cube waves, 
                 arma::cx_cube wavesBar, 
                 arma::vec& rho);
};

#endif
