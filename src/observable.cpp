#include "observable.h"

using namespace std;

//-----------------------------------------------------------------------------
Observable::Observable(string name):
  name_(name)
{}


//-----------------------------------------------------------------------------
Observable::~Observable()
{}

//-----------------------------------------------------------------------------
double Observable::mean([[maybe_unused]] PtrS<State> state, 
                        [[maybe_unused]] map<string,arma::vec> densities)
{
  throw logic_error("Not implemented in the daughter class of Observable");

  return 0.;
}

//-----------------------------------------------------------------------------
string Observable::getName()
{
  return name_;
}
