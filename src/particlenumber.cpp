#include "particlenumber.h"

using namespace std;

//-----------------------------------------------------------------------------
ParticleNumber::ParticleNumber(IsoType type,
                               std::function<double(double,double,double)> theta,
                               string name):
  Observable(),
  type_(type)
{
  if (type == IsoType::ISOVECTOR)
  {
    throw invalid_argument("ParticleNumber::ParticleNumber: IsoType::ISOVECTOR makes no sense");
  }

  // Name 
  name_ = name;
  if (name == "" && type == IsoType::NEUTRON)
  {
    name_ = "N";
  }
  if (name == "" && type == IsoType::PROTON)
  {
    name_ = "Z";
  }
  if (name == "" && type == IsoType::ISOSCALAR)
  {
    name_ = "A";
  }

  // Initialize the function
  if (!theta)
  {
    theta = [=]([[maybe_unused]] double x,
                [[maybe_unused]] double y,
                [[maybe_unused]] double z)
    {
      return 1.;
    };
  }

  function_ = [=](double x, double y, double z)
  {
    return theta(x,y,z);
  };
}


//-----------------------------------------------------------------------------
arma::vec ParticleNumber::meanList(ConfigurationList& configs)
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
 * Compute the expectation value for a State.
 */
double ParticleNumber::mean(PtrS<State> state,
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
double ParticleNumber::mean(Space& space, arma::vec rho)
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
  rho %= fOnMesh;

  return space.integrate(rho);
}
