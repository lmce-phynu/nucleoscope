#include "slaterstate.h"

using namespace std;

//-----------------------------------------------------------------------------
SlaterProduct::SlaterProduct(PtrS<Space> space):
  State(space)
{
}


//-----------------------------------------------------------------------------
/*
 * TODO: vectorize
 */
void SlaterProduct::calcRho(arma::vec& rho, IsoType type)
{
  int sign = 1;
  if (type == IsoType::ISOVECTOR)
  {
    sign = -1;
  }
  rho = arma::zeros(space_->size());

  // Neutrons
  if (type != IsoType::PROTON)
  {
    for (unsigned int iw = 0; iw < neutronWaveFunctions_.n_rows; iw++)
    {
      for (unsigned int is = 0; is < 2; is++)
      {
        for (unsigned int k = 0; k < neutronWaveFunctions_.n_slices; k++)
        {
          rho(k) += abs(neutronWaveFunctions_(iw, is, k)) * abs(neutronWaveFunctions_(iw, is, k));
        }
      }
    }
  }

  // Protons
  if (type != IsoType::NEUTRON)
  {
    for (unsigned int iw = 0; iw < protonWaveFunctions_.n_rows; iw++)
    {
      for (unsigned int is = 0; is < 2; is++)
      {
        for (unsigned int k = 0; k < protonWaveFunctions_.n_slices; k++)
        {
          rho(k) += sign * abs(protonWaveFunctions_(iw, is, k)) * abs(protonWaveFunctions_(iw, is, k));
        }
      }
    }
  }
}


//-----------------------------------------------------------------------------
int SlaterProduct::getN()
{
  return neutronWaveFunctions_.n_rows;
}


//-----------------------------------------------------------------------------
int SlaterProduct::getZ()
{
  return protonWaveFunctions_.n_rows;
}


//-----------------------------------------------------------------------------
arma::cx_rowvec SlaterProduct::calcMnRow(const Configuration& config, int i)
{
  int k  = space_->index(config.xn_(i), config.yn_(i), config.zn_(i));
  int is = config.sn_(i);
  if (k < 0) // outside of the box
  {
    return arma::zeros<arma::cx_rowvec>(config.xn_.n_cols);
  }
  else
  {
    return neutronWaveFunctions_.slice(k).col(is).t();
  }
}


//-----------------------------------------------------------------------------
arma::cx_rowvec SlaterProduct::calcMpRow(const Configuration& config, int i)
{
  int k  = space_->index(config.xp_(i), config.yp_(i), config.zp_(i));
  int is = config.sp_(i);
  if (k < 0) // outside of the box
  {
    return arma::zeros<arma::cx_rowvec>(config.xp_.n_cols);
  }
  else
  {
    return protonWaveFunctions_.slice(k).col(is).t();
  }
}


//-----------------------------------------------------------------------------
void SlaterProduct::calcMn(const Configuration& config, arma::cx_mat& M)
{
  for (unsigned int i = 0; i < config.xn_.n_cols; i++)
  {
    M.row(i) = calcMnRow(config, i);
  }
}


//-----------------------------------------------------------------------------
void SlaterProduct::calcMp(const Configuration& config, arma::cx_mat& M)
{
  for (unsigned int i = 0; i < config.xp_.n_cols; i++)
  {
    M.row(i) = calcMpRow(config, i);
  }
}

