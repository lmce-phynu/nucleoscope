#include "squareradius.h"

using namespace std;

//-----------------------------------------------------------------------------
SquareRadius::SquareRadius(int N, int Z, IsoType type):
  Observable(),
  N_(N),
  Z_(Z),
  type_(type)
{
  // Name 
  ostringstream s;
  s<<"R2"<<strtools::isoTypeToStr(type);
  name_ = s.str();

  alpha_ = -1.;
  if (type == IsoType::NEUTRON)
  {
    alpha_ = 1./N_;
  }
  else if(type == IsoType::PROTON)
  {
    alpha_ = 1./Z_;
  }
  else if(type == IsoType::ISOSCALAR)
  {
    alpha_ = 1./(N_+Z_);
  }

  // TODO: function that can batch things
  function_ = [=](double x, double y, double z)
  {
    return alpha_ * (x*x + y*y + z*z);
  };

}


//-----------------------------------------------------------------------------
arma::vec SquareRadius::meanList(ConfigurationList& configs)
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
    if (! (type_ == IsoType::PROTON) )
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
double SquareRadius::mean(PtrS<State> state,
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
double SquareRadius::mean(Space& space, arma::vec rho)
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
