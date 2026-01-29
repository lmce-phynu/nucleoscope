#include "logproba.h"

using namespace std;

//-----------------------------------------------------------------------------
LogProba::LogProba():
  Observable("logP")
{
}


//-----------------------------------------------------------------------------
double LogProba::mean([[maybe_unused]] PtrS<State> state,
                      [[maybe_unused]] map<string,arma::vec> densities)
{
  return 0.;
}


//-----------------------------------------------------------------------------
arma::vec LogProba::meanList(ConfigurationList& configs)
{
  arma::vec res = arma::zeros(configs.size());

  for (unsigned int i = 0; i < configs.size(); i++)
  {
    res(i) = configs.logProba_(i);
  }

  return res;
}
