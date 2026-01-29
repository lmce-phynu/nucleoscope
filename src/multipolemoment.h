#ifndef MULTIPOLEMOMENT_H
#define MULTIPOLEMOMENT_H

#include <cmath>

#include <armadillo> 

#include "defines.h"
#include "observable.h"
#include "configurationlist.h"
#include "state.h"

//-----------------------------------------------------------------------------
/**
 * Implement the observable
 * \f[ \hat{Q}_{lm} = \hat{r}^l Re( Y_{lm}(\theta,\phi) ) \f]
 */
class MultipoleMoment: public Observable
{
  public:
    MultipoleMoment(int l, int m, IsoType type=IsoType::ISOSCALAR);

    arma::vec meanList(ConfigurationList& configs);
    double mean(PtrS<State> state, 
                std::map<std::string,arma::vec> densities=std::map<std::string,arma::vec>());
    double mean(Space& space, arma::vec rho);

  private:
    int l_;
    int m_;
    IsoType type_;
    /// A function returning Re(r^l * Y_lm)
    std::function<double(double,double,double)> function_;
};

#endif
