#ifndef QNECK_H
#define QNECK_H

#include <cmath>

#include <armadillo> 

#include "defines.h"
#include "observable.h"
#include "configurationlist.h"

//-----------------------------------------------------------------------------
/**
 * Implement the observable
 * \f[  \f]
 */
class QNeck: public Observable
{
  public:
    QNeck(double zNeck, double sigma=sqrt(0.5), IsoType type=IsoType::ISOSCALAR);

    arma::vec meanList(ConfigurationList& configs);
    double mean(Space& space, arma::vec rho);
    double mean(PtrS<State> state, 
                std::map<std::string,arma::vec> densities=std::map<std::string,arma::vec>());

  private:
    std::function<double(double,double,double)> function_;
    double zNeck_;
    double sigma_;
    IsoType type_;
};

#endif
