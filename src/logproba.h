#ifndef LOGPROBA_H
#define LOGPROBA_H

#include <cmath>

#include <armadillo> 

#include "observable.h"
#include "configurationlist.h"
#include "state.h"

//-----------------------------------------------------------------------------
/**
 * Simply return the log probability of a configuration
 */
class LogProba: public Observable
{
  public:
    LogProba();

    arma::vec meanList(ConfigurationList& configs);
    virtual double mean(PtrS<State> state, 
                        std::map<std::string,arma::vec> densities=std::map<std::string,arma::vec>());

  private:

};

#endif
