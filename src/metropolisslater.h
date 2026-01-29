#ifndef METROPOLISSLATER_H
#define METROPOLISSLATER_H

#include <random>
#include <iostream>

#include <armadillo>

#include "defines.h"
#include "dictionary.h"
#include "configuration.h"
#include "configurationlist.h"
#include "slaterstate.h"
#include "sampler.h"

// -----------------------------------------------------------------------------
/** \brief A sampler of configurations from a Slater state
 * 
 * This class implements a Metropolis algorithm to sample from Slater states.
 */
class MetropolisSlater: public Sampler
{
  public:
    MetropolisSlater(PtrS<SlaterProduct> state, 
                     Dictionary config,
                     arma::vec rho=arma::zeros(0));

    void initialize(const Dictionary& userConfig,
                    int id,
                    arma::vec rho);
    void sample(ConfigurationList& configs);

    void save(std::ostream& out);

    void oneStepNeutron();
    void oneStepProton();
    double getAcceptanceRate(bool isProton);

    int getIter();
    void dumpInfo(std::ostream& out);

    ConfigurationList createEmptyConfigurationList(unsigned int size);
    Configuration     createEmptyConfiguration();

  private:
    /// The state from which we sample
    PtrS<SlaterProduct> state_;
    /// Last accepted configuration
    Configuration config_;
    /// Last square matrix on wich we evaluated the neutron determinant
    arma::cx_mat Mn_; // Mn(i,j) = phi_j(r_i)
    /// Last logarithm of |det(Mn)|
    double logProbaN_;
    /// Last square matrix on wich we evaluated the proton determinant
    arma::cx_mat Mp_;
    /// Last logarithm of |det(Mp)|
    double logProbaP_;
    /// Width of spatial steps
    double stepWidth_;
    /// Probability to make a spin flip
    double spinFlipRate_;

    int jump_;
    unsigned int iter_;

    double acceptedN_ = 0.;
    double acceptedP_ = 0.;
};

#endif
