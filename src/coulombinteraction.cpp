#include "coulombinteraction.h"

using namespace std;

//-----------------------------------------------------------------------------
CoulombInteraction::CoulombInteraction(std::function<double(double,double,double)> theta1,
                                       std::function<double(double,double,double)> theta2,
                                       std::string name):
  Observable(name),
  theta1_(theta1),
  theta2_(theta2)
{
  if (name == "")
  {
    name_ = "VCoul";
  }
  if (!theta1)
  {
    theta1_ = [=]([[maybe_unused]] double x, 
                  [[maybe_unused]] double y, 
                  [[maybe_unused]] double z)
    {
      return 1.;
    };
  }
  if (!theta2)
  {
    theta2_ = [=]([[maybe_unused]] double x, 
                  [[maybe_unused]] double y,
                  [[maybe_unused]] double z)
    {
      return 1.;
    };
  }
}


//-----------------------------------------------------------------------------
/**
 * TODO: implement
 */
double CoulombInteraction::mean([[maybe_unused]] PtrS<State> state,
                                [[maybe_unused]] map<string,arma::vec> densities)
{
  return 0.;
}


//-----------------------------------------------------------------------------
arma::vec CoulombInteraction::meanList(ConfigurationList& configs)
{
  arma::vec res = arma::zeros(configs.size());

  for (unsigned int i = 0; i < configs.size(); i++)
  {
    // Protons
    for(unsigned int j1 = 0; j1 < configs.xp_.n_cols; j1++)
    {
      double x1 = configs.xp_(i,j1);
      double y1 = configs.yp_(i,j1);
      double z1 = configs.zp_(i,j1);
      for(unsigned int j2 = j1+1; j2 < configs.xp_.n_cols; j2++)
      {
        double x2 = configs.xp_(i,j2);
        double y2 = configs.yp_(i,j2);
        double z2 = configs.zp_(i,j2);

        double dx = x1 - x2;
        double dy = y1 - y2;
        double dz = z1 - z2;
        double d = sqrt(dx*dx + dy*dy + dz*dz);
        if(d <= 0.88 ) d = 0.88 ;                                     // 0.88 fm is the proton's charge radius.        
        res(i) += 0.5 * 1./d * theta1_(x1,y1,z1) * theta2_(x2,y2,z2);
        res(i) += 0.5 * 1./d * theta1_(x2,y2,z2) * theta2_(x1,y1,z1);
      }
    }
  }
  res *= echarge2_;

  return res;
}
