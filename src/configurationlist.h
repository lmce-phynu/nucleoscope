#ifndef CONFIGURATIONLIST_H
#define CONFIGURATIONLIST_H

#include <armadillo>

#include "configuration.h"

// -----------------------------------------------------------------------------
/** \brief A set of configurations
 * 
 */
class ConfigurationList
{
  public:
    ConfigurationList(int N, int Z, int size);

    unsigned int size();
    void set(int i, const Configuration& config);
    void get(int i, Configuration& config);

    /// x-coordinate of the neutrons (xn_(i,j) = x for the j'th neutron in the i'th configuration)
    arma::mat  xn_;
    /// y-coordinate of the neutrons
    arma::mat  yn_;
    /// z-coordinate of the neutrons
    arma::mat  zn_;
    /// Spin of the neutrons
    arma::mat sn_;
    /// x-coordinate of the protons (xn_(i,j) = x for the j'th neutron in the i'th configuration)
    arma::mat  xp_;
    /// y-coordinate of the protons
    arma::mat  yp_;
    /// z-coordinate of the protons 
    arma::mat  zp_;
    /// Spin of the protons
    arma::mat sp_;
    /// log(F) where F is proportional to the probability distribution
    arma::vec logProba_;
};

#endif
