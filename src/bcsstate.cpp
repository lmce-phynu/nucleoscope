#include "bcsstate.h"

using namespace std;


//-----------------------------------------------------------------------------
BCSProduct::BCSProduct(PtrS<Space> space, Interpolation interp):
  State(space),
  interpolation_(interp)
{
}




//-----------------------------------------------------------------------------
void BCSProduct::calcDerivatives()
{
  arma::mat Dx = space_->lagrangeFourierDx();
  arma::mat Dy = space_->lagrangeFourierDy();
  arma::mat Dz = space_->lagrangeFourierDz();

  for (int ia = 0; ia < 3; ia++)
  {
    pWavesGradient_[ia]    = arma::cx_cube(space_->size(), 2, vp_.n_rows);
    pWavesBarGradient_[ia] = arma::cx_cube(space_->size(), 2, vp_.n_rows);
  }
  for (unsigned int iw = 0; iw < vp_.n_rows; iw ++)
  {
    for (int is = 0; is < 2; is++)
    {
      pWavesGradient_[0].slice(iw).col(is) = space_->calcDx(pWaves_.slice(iw).col(is), Dx);
      pWavesGradient_[1].slice(iw).col(is) = space_->calcDy(pWaves_.slice(iw).col(is), Dy);
      pWavesGradient_[2].slice(iw).col(is) = space_->calcDz(pWaves_.slice(iw).col(is), Dz);

      pWavesBarGradient_[0].slice(iw).col(is) = space_->calcDx(pWavesBar_.slice(iw).col(is), Dx);
      pWavesBarGradient_[1].slice(iw).col(is) = space_->calcDy(pWavesBar_.slice(iw).col(is), Dy);
      pWavesBarGradient_[2].slice(iw).col(is) = space_->calcDz(pWavesBar_.slice(iw).col(is), Dz);
    }
  }

  for (int ia = 0; ia < 3; ia++)
  {
    nWavesGradient_[ia]    = arma::cx_cube(space_->size(), 2, vn_.n_rows);
    nWavesBarGradient_[ia] = arma::cx_cube(space_->size(), 2, vn_.n_rows);
  }
  for (unsigned int iw = 0; iw < vn_.n_rows; iw ++)
  {
    for (int is = 0; is < 2; is++)
    {
      nWavesGradient_[0].slice(iw).col(is) = space_->calcDx(nWaves_.slice(iw).col(is), Dx);
      nWavesGradient_[1].slice(iw).col(is) = space_->calcDy(nWaves_.slice(iw).col(is), Dy);
      nWavesGradient_[2].slice(iw).col(is) = space_->calcDz(nWaves_.slice(iw).col(is), Dz);

      nWavesBarGradient_[0].slice(iw).col(is) = space_->calcDx(nWavesBar_.slice(iw).col(is), Dx);
      nWavesBarGradient_[1].slice(iw).col(is) = space_->calcDy(nWavesBar_.slice(iw).col(is), Dy);
      nWavesBarGradient_[2].slice(iw).col(is) = space_->calcDz(nWavesBar_.slice(iw).col(is), Dz);
    }
  }
}


//-----------------------------------------------------------------------------
/*
 * TODO: vectorize
 */
void BCSProduct::calcRho(arma::vec& rho, IsoType type)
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
    for (unsigned int iw = 0; iw < vn_.n_rows; iw++)
    {
      for (unsigned int is = 0; is < 2; is++)
      {
        for (int k = 0; k < space_->size(); k++)
        {
          double phiModulus = abs(nWaves_(k, is, iw));
          rho(k) += vn_(iw)*vn_(iw) * phiModulus*phiModulus;

          phiModulus = abs(nWavesBar_(k, is, iw));
          rho(k) += vn_(iw)*vn_(iw) * phiModulus*phiModulus;
        }
      }
    }
  }

  // Protons
  if (type != IsoType::NEUTRON)
  {
    for (unsigned int iw = 0; iw < vp_.n_rows; iw++)
    {
      for (unsigned int is = 0; is < 2; is++)
      {
        for (int k = 0; k < space_->size(); k++)
        {
          double phiModulus = abs(pWaves_(k, is, iw));
          rho(k) += sign * vp_(iw)*vp_(iw) * phiModulus*phiModulus;

          phiModulus = abs(pWavesBar_(k, is, iw));
          rho(k) += sign * vp_(iw)*vp_(iw) * phiModulus*phiModulus;
        }
      }
    }
  }
}


//-----------------------------------------------------------------------------
unsigned int BCSProduct::calcCutoffId(arma::vec sortedV2, double cutoff)
{
  arma::vec cumulativeV2 = arma::cumsum(sortedV2);
  unsigned int size = cumulativeV2.n_rows;
  double sum = cumulativeV2(size-1);
  unsigned int iCutoff = 0;
  while (iCutoff < cumulativeV2.n_rows-1)
  {
    if ( (sum - cumulativeV2(iCutoff)) / sum < cutoff )
    {
      break;
    }
    else
    {
      iCutoff++;
    }
  }

  return iCutoff;
}


//-----------------------------------------------------------------------------
/**
 * Return the column for all k: phi_k(r,s) 
 * Uses the lagrange-Fourier interpolation
 * @param waves An arma::cube containing the discretized canoncial wavefunctions
 * @param x     x coordinate of the particle
 * @param y     y coordinate of the particle
 * @param z     z coordinate of the particle
 * @param s     spin of the particle
 * @param basis Optional pre-computed evaluation of all the basis functions at the position
 */
void BCSProduct::calcPhiLagrangeFourier(
    const arma::cx_cube& waves, 
    double x,
    double y,
    double z, 
    int s,
    arma::cx_vec& phik,
    arma::vec basis)
{
  int id = space_->index(x, y, z);
  if (id < 0) // particle outside of the box
  {
    phik.zeros();
  }
  else
  {
    if (int(basis.n_rows) != space_->size())
    {
      basis = space_->lagrangeFourier(x, y, z);
    }

    for (unsigned int k = 0; k < phik.n_rows; k++)
    {
      phik(k) = arma::as_scalar( (waves.slice(k).col(s)).st() * basis);
    }
  }
}


//-----------------------------------------------------------------------------
/**
 * Return the column for all k: phi_k(r,s) 
 * Uses a constant interpolation in each cell
 * @param waves An arma::cube containing the discretized canoncial wavefunctions
 * @param x     x coordinate of the particle
 * @param y     y coordinate of the particle
 * @param z     z coordinate of the particle
 * @param s     spin of the particle
 */
void BCSProduct::calcPhiConstant(
    const arma::cx_cube& waves, 
    double x,
    double y,
    double z, 
    int s,
    arma::cx_vec& phik)
{
  int id = space_->index(x, y, z);
  if (id < 0) // particle outside of the box
  {
    phik.zeros();
  }
  else
  {
    for (unsigned int k = 0; k < phik.n_rows; k++)
    {
      phik(k) = waves(id, s, k);
    }
  }
}


//-----------------------------------------------------------------------------
/**
 * Return the column for all k: phi_k(r,s) 
 * Uses a linear interpolation in the cells
 * @param waves An arma::cube containing the discretized canoncial wavefunctions
 * @param x     x coordinate of the particle
 * @param y     y coordinate of the particle
 * @param z     z coordinate of the particle
 * @param s     spin of the particle
 */
void BCSProduct::calcPhiLinear(
    const arma::cx_cube& waves, 
    const array<arma::cx_cube, 3>& wavesGradient, 
    double x,
    double y,
    double z, 
    int s,
    arma::cx_vec& phik)
{
  int id = space_->index(x, y, z);
  if (id < 0) // particle outside of the box
  {
    phik.zeros();
  }
  else // normal case
  {
    double x0, y0, z0;
    space_->coordinates(id, x0, y0, z0);
    double dx = x - x0;
    double dy = y - y0;
    double dz = z - z0;

    for (unsigned int iw = 0; iw < phik.n_rows; iw++)
    {
      phik(iw)  = waves(id, s, iw);
    }
    for (unsigned int iw = 0; iw < phik.n_rows; iw++)
    {
      phik(iw) += wavesGradient[0](id, s, iw) * dx;
    }
    for (unsigned int iw = 0; iw < phik.n_rows; iw++)
    {
      phik(iw) += wavesGradient[1](id, s, iw) * dy;
    }
    for (unsigned int iw = 0; iw < phik.n_rows; iw++)
    {
      phik(iw) += wavesGradient[2](id, s, iw) * dz;
    }
  }
}

//-----------------------------------------------------------------------------
/**
 * Return the column for all k: phi_k(r,s) 
 */
arma::cx_vec BCSProduct::calcPhiN(
    double x,
    double y,
    double z, 
    int s,
    arma::vec basis)
{
  arma::cx_vec phik(vn_.n_rows);
  if (interpolation_ == Interpolation::LINEAR)
  {
    calcPhiLinear(nWaves_, nWavesGradient_, x, y, z, s, phik);
  }
  else if(interpolation_ == Interpolation::EXACT)
  {
    calcPhiLagrangeFourier(nWaves_, x, y, z, s, phik, basis);
  }
  else if (interpolation_ == Interpolation::CONSTANT)
  {
    calcPhiConstant(nWaves_, x, y, z, s, phik);
  }
  else
  {
    throw logic_error("Unknown interpolation scheme");
  }
  return phik;
}


//-----------------------------------------------------------------------------
/**
 * Return the column for all k: phi_k(r,s) 
 */
arma::cx_vec BCSProduct::calcPhiBarN(
    double x,
    double y,
    double z, 
    int s,
    arma::vec basis)
{
  arma::cx_vec phik(vn_.n_rows);
  if (interpolation_ == Interpolation::LINEAR)
  {
    calcPhiLinear(nWavesBar_, nWavesBarGradient_, x, y, z, s, phik);
  }
  else if(interpolation_ == Interpolation::EXACT)
  {
    calcPhiLagrangeFourier(nWavesBar_, x, y, z, s, phik, basis);
  }
  else if (interpolation_ == Interpolation::CONSTANT)
  {
    calcPhiConstant(nWavesBar_, x, y, z, s, phik);
  }
  else
  {
    throw logic_error("Unknown interpolation scheme");
  }
  return phik;
}

//-----------------------------------------------------------------------------
/**
 * Same as calcPhiN but for protons
 */
arma::cx_vec BCSProduct::calcPhiP(
    double x,
    double y,
    double z, 
    int s,
    arma::vec basis)
{
  arma::cx_vec phik(vp_.n_rows);
  if (interpolation_ == Interpolation::LINEAR)
  {
    calcPhiLinear(pWaves_, pWavesGradient_, x, y, z, s, phik);
  }
  else if(interpolation_ == Interpolation::EXACT)
  {
    calcPhiLagrangeFourier(pWaves_, x, y, z, s, phik, basis);
  }
  else if (interpolation_ == Interpolation::CONSTANT)
  {
    calcPhiConstant(pWaves_, x, y, z, s, phik);
  }
  else
  {
    throw logic_error("Unknown interpolation scheme");
  }
  return phik;
}


//-----------------------------------------------------------------------------
/**
 * Same as calcPhiBarN but for protons
 */
arma::cx_vec BCSProduct::calcPhiBarP(
    double x,
    double y,
    double z, 
    int s,
    arma::vec basis)
{
  arma::cx_vec phik(vp_.n_rows);
  if     (interpolation_ == Interpolation::LINEAR)
  {
    calcPhiLinear(pWavesBar_, pWavesBarGradient_, x, y, z, s, phik);
  }
  else if(interpolation_ == Interpolation::EXACT)
  {
    calcPhiLagrangeFourier(pWavesBar_, x, y, z, s, phik, basis);
  }
  else if (interpolation_ == Interpolation::CONSTANT)
  {
    calcPhiConstant(pWavesBar_, x, y, z, s, phik);
  }
  else
  {
    throw logic_error("Unknown interpolation scheme");
  }
  return phik;
}


//-----------------------------------------------------------------------------
Interpolation BCSProduct::getInterpolation()
{
  return interpolation_;
}
