#ifndef METROPOLISPROJECTEDBCS_H
#define METROPOLISPROJECTEDBCS_H

#include <random>
#include <iostream>
#include <algorithm>

#include <armadillo>

#include "defines.h"
#include "dictionary.h"
#include "configuration.h"
#include "configurationlist.h"
#include "pbcsstate.h"
#include "sampler.h"

// -----------------------------------------------------------------------------
/** \brief A sampler of configurations from a ProjectedBCS state
 * 
 * This class implements a Metropolis algorithm to sample from ProjectedBCS states.
 */
class MetropolisProjectedBCS: public Sampler
{
  public:
    MetropolisProjectedBCS(PtrS<PBCSProduct> state, 
                           int N,
                           int Z,
                           Dictionary config,
                           arma::vec rho=arma::zeros(0));

    void initialize(const Dictionary& userConfig, 
                    int id,
                    arma::vec rho=arma::zeros(0));
    void sample(ConfigurationList& configs);

    void oneStepNeutron();
    void oneStepNeutronPair();
    void oneStepProton();
    double getAcceptanceRate(bool isProton);

    int getIter();
    void dumpInfo(std::ostream& out);

    void save(std::ostream& out);

    ConfigurationList createEmptyConfigurationList(unsigned int size);
    Configuration     createEmptyConfiguration();

  private:
    int N_;
    int Z_;
    /// The state from which we sample
    PtrS<PBCSProduct> state_;
    /// Last accepted configuration
    Configuration config_;
    /// Last accepted Phi matrix:    Phi_ki    = phi_k(r_i,s_i)
    arma::cx_mat PhiN_;
    /// Last accepted PhiBar matrix: PhiBar_ki = phi_bar(k)(r_i,s_i)
    arma::cx_mat PhiBarN_;
    /// Last accepted Phi matrix:    Phi_ki    = phi_k(r_i,s_i)
    arma::cx_mat PhiP_;
    /// Last accepted PhiBar matrix: PhiBar_ki = phi_bar(k)(r_i,s_i)
    arma::cx_mat PhiBarP_;
    /// Last square matrix on wich we evaluated the neutron determinant
    arma::cx_mat Zn_;
    /// Last logarithm of |det(Zn)|^2
    double logProbaN_;
    /// Last square matrix on wich we evaluated the proton determinant
    arma::cx_mat Zp_;
    /// Last logarithm proba
    double logProbaP_;
    /// Width of spatial steps
    double stepWidth_;
    /// Probability to make a spin flip
    double spinFlipRate_;

    int jump_;
    unsigned int iter_;

    double acceptedN_ = 0.;
    double acceptedP_ = 0.;

    /// Interpolation scheme
    Interpolation interpolation_;

    double calcLogProba(const arma::cx_mat& Z);

};

#endif
