#ifndef CONFIGURATION_H
#define CONFIGURATION_H

#include <iostream>

#include <armadillo>

// -----------------------------------------------------------------------------
/** \brief A set of configurations
 * 
 */
class Configuration
{
  public:
    Configuration(int N, int Z);
    Configuration(const Configuration& config);
    Configuration& operator=(const Configuration&);

    void save(std::ostream& s);
    void load(std::istream& s);

    /// x-coordinate of the neutrons (xn_(i,j) = x for the j'th neutron in the i'th configuration)
    arma::rowvec  xn_;
    /// y-coordinate of the neutrons
    arma::rowvec  yn_;
    /// z-coordinate of the neutrons
    arma::rowvec  zn_;
    /// Spin of the neutrons
    arma::rowvec sn_;
    /// x-coordinate of the protons (xn_(i,j) = x for the j'th neutron in the i'th configuration)
    arma::rowvec  xp_;
    /// y-coordinate of the protons
    arma::rowvec  yp_;
    /// z-coordinate of the protons 
    arma::rowvec  zp_;
    /// Spin of the protons
    arma::rowvec sp_;
    /// the logProba of the configuration up to a constant
    double logProba_;
};

// -----------------------------------------------------------------------------
std::ostream& operator<<(std::ostream& os, const Configuration& dt);

#endif
