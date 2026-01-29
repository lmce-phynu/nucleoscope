#ifndef SQUARERADIUS_H
#define SQUARERADIUS_H

#include <cmath>

#include <armadillo> 

#include "defines.h"
#include "observable.h"
#include "configurationlist.h"
#include "slaterstate.h"

//-----------------------------------------------------------------------------
/**
 * Implement the observable
 * \f[ r^2 \f]
 */
class SquareRadius: public Observable
{
  public:
    SquareRadius(int N, int Z, IsoType type=IsoType::ISOSCALAR);

    arma::vec meanList(ConfigurationList& configs);
    double mean(Space& space, arma::vec rho);
    double mean(PtrS<State> state, 
                std::map<std::string,arma::vec> densities=std::map<std::string,arma::vec>());

  private:
    std::function<double(double,double,double)> function_;
    int N_;
    int Z_;
    double alpha_;
    IsoType type_;
};

#endif
