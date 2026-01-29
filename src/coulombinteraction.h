#ifndef COULOMBINTERACTION_H
#define COULOMBINTERACTION_H

#include <cmath>

#include <armadillo> 

#include "observable.h"
#include "configurationlist.h"
#include "state.h"

//-----------------------------------------------------------------------------
/**
 * Implement the Coulomb interaction
 */
class CoulombInteraction: public Observable
{
  public:
    CoulombInteraction(std::function<double(double,double,double)> theta1=nullptr,
                       std::function<double(double,double,double)> theta2=nullptr,
                       std::string name="");

    arma::vec meanList(ConfigurationList& configs);
    double mean(PtrS<State> state, 
                std::map<std::string,arma::vec> densities=std::map<std::string,arma::vec>());

  private:
    /// Sky3D value for e^2 / (4\pi\epsilon_0)
    double echarge2_ = 1.43989; 
    /// A theta function defining a spatial zone 1
    std::function<double(double,double,double)> theta1_;
    /// A theta function defining a spatial zone 2
    std::function<double(double,double,double)> theta2_;
};

#endif
