#ifndef COORDINATEMOMENT_H
#define COORDINATEMOMENT_H

#include <cmath>

#include <armadillo> 

#include "observable.h"
#include "configurationlist.h"
#include "state.h"

//-----------------------------------------------------------------------------
/**
 * Implement the observable
 * \f[ alpha * (x^i + y^j + z^k) \f]
 */
class CoordinateMoment: public Observable
{
  public:
    CoordinateMoment(int i, int j, int k, double alpha=1., 
                     IsoType type=IsoType::ISOSCALAR, 
                     std::string name="");

    arma::vec meanList(ConfigurationList& configs);
    double mean(PtrS<State> state, 
                std::map<std::string,arma::vec> densities=std::map<std::string,arma::vec>());
    double mean(Space& space, const arma::vec& rho);

  private:
    int i_;
    int j_;
    int k_;
    double alpha_;
    IsoType type_;

    /// The function
    std::function<double(double,double,double)> function_;
};

#endif
