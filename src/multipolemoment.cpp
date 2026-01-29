#include "multipolemoment.h"

using namespace std;

//-----------------------------------------------------------------------------
MultipoleMoment::MultipoleMoment(int l, int m, IsoType type):
  Observable(),
  l_(l),
  m_(m),
  type_(type)
{
  if (l_ < 0 or abs(m_) > l_){
    throw invalid_argument("Wrong quantum numbers for the spherical harmonic");
  }

  // Name 
  ostringstream s;
  s<<"Q"<<l<<m<<strtools::isoTypeToStr(type);
  name_ = s.str();

  // Initialize the r^l*Y_lm funciton
  function_ = [=](double x, double y, double z)
  {
    double d = sqrt(x*x + y*y + z*z);
    double thetaRad = acos(z/d);
    if(d < 1.e-100) // Avoiding NaN when d goes to zero
    {
      thetaRad = 1;
    }
    double phiRad = atan2(y,x);

    double ylm = 0.0;
    if(m_ < 0)
    {
      ylm = sqrt(2)*pow(-1.,abs(m_)) * sph_legendre(l_,abs(m_),thetaRad)*sin(abs(m_)*phiRad);  
    }
    else if(m_ > 0)
    {
      ylm = sqrt(2)*pow(-1.,m_) * sph_legendre(l_,m_,thetaRad)*cos(m_*phiRad);
    }
    else
    {
      ylm = sph_legendre(l_,m_,thetaRad);
    }

    return pow(d,l_) * ylm; 
  };
}


//-----------------------------------------------------------------------------
arma::vec MultipoleMoment::meanList(ConfigurationList& configs)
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
double MultipoleMoment::mean(PtrS<State> state,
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
double MultipoleMoment::mean(Space& space, arma::vec rho)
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
