#ifndef OBSERVABLE_H
#define OBSERVABLE_H

#include <exception>

#include <armadillo> 

#include "configurationlist.h"
#include "slaterstate.h"

//-----------------------------------------------------------------------------
/**
 * Mother class for obserable
 */
class Observable
{
  public:
    Observable(std::string name="");
    virtual ~Observable();

    std::string getName();

    virtual double mean(PtrS<State> state, 
                        std::map<std::string,arma::vec> densities=std::map<std::string,arma::vec>());
    virtual arma::vec meanList(ConfigurationList& configs)=0;

  protected:
    std::string name_;
};

#endif
