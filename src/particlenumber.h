#ifndef PARTICLENUMBER_H
#define PARTICLENUMBER_H

#include <cmath>

#include <armadillo> 

#include "defines.h"
#include "observable.h"
#include "configurationlist.h"
#include "state.h"

//-----------------------------------------------------------------------------
/**
 * Implement the observable
 * \f[ \hat{N} = \Theta(r)  \f]
 * where $\Theta$ is a filter function that is one inside a volume and zero outside.
 */
class ParticleNumber: public Observable
{
  public:
    ParticleNumber(IsoType type=IsoType::ISOSCALAR, 
                   std::function<double(double,double,double)> theta=nullptr,
                   std::string name="");

    arma::vec meanList(ConfigurationList& configs);
    double mean(PtrS<State> state, 
                std::map<std::string,arma::vec> densities=std::map<std::string,arma::vec>());
    double mean(Space& space, arma::vec rho);

  private:
    IsoType type_;
    /// A function returning Re(r^l * Y_lm)
    std::function<double(double,double,double)> function_;
};

#endif
