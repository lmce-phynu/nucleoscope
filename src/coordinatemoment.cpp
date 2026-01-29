#include "coordinatemoment.h"

using namespace std;

//-----------------------------------------------------------------------------
CoordinateMoment::CoordinateMoment(int i, int j, int k, double alpha, 
                                   IsoType type, string name):
  Observable(name),
  i_(i),
  j_(j),
  k_(k),
  alpha_(alpha),
  type_(type)
{
  // Initialize the function
  function_ = [=](double x, double y, double z)
  {
    return alpha_ * pow(x, i) * pow(y, j) * pow(z, k);
  };
}


//-----------------------------------------------------------------------------
arma::vec CoordinateMoment::meanList(ConfigurationList& configs)
{
  arma::vec res = arma::zeros(configs.size());

  int sign = 1;
  if (type_ == IsoType::ISOVECTOR)
  {
    sign = -1;
  }

  for (unsigned int i = 0; i < configs.size(); i++)
  {
    // Neutrons
    if (type_ != IsoType::PROTON)
    {
      for(unsigned int j = 0; j < configs.xn_.n_cols; j++)
      {
        res(i) += function_(configs.xn_(i,j), configs.yn_(i,j), configs.zn_(i,j));
      }
    }

    // Protons
    if (type_ != IsoType::NEUTRON)
    {
      for(unsigned int j = 0; j < configs.xp_.n_cols; j++)
      {
        res(i) += sign * function_(configs.xp_(i,j), configs.yp_(i,j), configs.zp_(i,j));
      }
    }
  }

  return res;
}


//-----------------------------------------------------------------------------
/**
 * Compute the expectation value for Slater State.
 * If rho has the expected size, it is used to compute the result.
 * Otherwise the density is first computed.
 */
double CoordinateMoment::mean(PtrS<State> state,
                              map<string,arma::vec> densities)
{
  Space space   = *state->getSpace();

  arma::vec rho;
  if      (type_ == IsoType::NEUTRON && densities.count("rhon"))
  {
    rho = densities["rhon"];
  }
  else if (type_ == IsoType::PROTON && densities.count("rhon"))
  {
    rho = densities["rhop"];
  }
  else if (type_ == IsoType::ISOSCALAR 
           && densities.count("rhon")
           && densities.count("rhop"))
  {
    rho = densities["rhon"] + densities["rhop"];
  }
  else if (type_ == IsoType::ISOVECTOR
           && densities.count("rhon")
           && densities.count("rhop"))
  {
    rho = densities["rhon"] - densities["rhop"];
  }
  else
  {
    state->calcRho(rho, type_);
  }

  return mean(space, rho);
}


//-----------------------------------------------------------------------------
double CoordinateMoment::mean(Space& space, const arma::vec& rho)
{
  unsigned int spaceSize = space.size();
  if (rho.n_rows != spaceSize)
  {
    throw invalid_argument("CoordintateMoment::mean, inconstitent size of rho and space");
  }

  arma::vec fOnMesh(spaceSize);
  double x,y,z;
  for (unsigned int i = 0; i < spaceSize; i++)
  {
    space.coordinates(i, x, y, z);
    fOnMesh(i) = function_(x, y, z);
  }
  arma::vec tmp = rho;
  tmp %= fOnMesh;

  return space.integrate(tmp);
}
