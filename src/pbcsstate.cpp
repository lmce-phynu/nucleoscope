#include "pbcsstate.h"

using namespace std;
using namespace std::complex_literals;

//-----------------------------------------------------------------------------
/**
 * Create a projected BCS state with good neutron and proton particle numbers.
 */
PBCSProduct::PBCSProduct(PtrS<BCSProduct> state, int N, int Z, int nTheta):
  State(state->getSpace()),
  bcsState_(state),
  nTheta_(nTheta),
  N_(N),
  Z_(Z)
{
}


//-----------------------------------------------------------------------------
complex<double> PBCSProduct::calcZBarNij(const arma::cx_mat& Phi, 
                                       const arma::cx_mat& PhiBar,
                                       int i,
                                       int j)
{
  arma::vec vOverU(bcsState_->vn_.n_rows);
  arma::vec epsilon = 1e-14 * arma::ones(bcsState_->un_.n_rows);;
  arma::vec u = arma::max(bcsState_->un_, epsilon);
  vOverU = bcsState_->vn_ / u;

  complex<double> Zij = arma::as_scalar( Phi.col(i).st() * (vOverU % PhiBar.col(j)) );
  complex<double> Zji = arma::as_scalar( Phi.col(j).st() * (vOverU % PhiBar.col(i)) );

  return Zij - Zji;
}


//-----------------------------------------------------------------------------
complex<double> PBCSProduct::calcZBarPij(const arma::cx_mat& Phi, 
                                       const arma::cx_mat& PhiBar,
                                       int i,
                                       int j)
{
  arma::vec vOverU(bcsState_->vp_.n_rows);
  arma::vec epsilon = 1e-14 * arma::ones(bcsState_->up_.n_rows);;
  arma::vec u = arma::max(bcsState_->up_, epsilon);
  vOverU = bcsState_->vp_ / u;

  complex<double> Zij = arma::as_scalar( Phi.col(i).st() * (vOverU % PhiBar.col(j)) );
  complex<double> Zji = arma::as_scalar( Phi.col(j).st() * (vOverU % PhiBar.col(i)) );

  return Zij - Zji;
}


//-----------------------------------------------------------------------------
arma::cx_mat PBCSProduct::calcZMatN(const arma::cx_mat& Phi, const arma::cx_mat& PhiBar)
{
  unsigned int nPart = N_;
  arma::cx_mat Z(nPart, nPart);

  for (unsigned int i = 0; i < nPart; i++)
  {
    Z(i,i) = 0.;
    for (unsigned int j = i+1; j < nPart; j++)
    {
      Z(i,j) = calcZBarNij(Phi, PhiBar, i, j);
      Z(j,i) = - Z(i,j);
    }
  }

  return Z;
}


//-----------------------------------------------------------------------------
arma::cx_mat PBCSProduct::calcZMatP(const arma::cx_mat& Phi, const arma::cx_mat& PhiBar)
{
  unsigned int nPart = Z_;
  arma::cx_mat Z(nPart, nPart);

  for (unsigned int i = 0; i < nPart; i++)
  {
    Z(i,i) = 0.;
    for (unsigned int j = i+1; j < nPart; j++)
    {
      Z(i,j) = calcZBarPij(Phi, PhiBar, i, j);
      Z(j,i) = - Z(i,j);
    }
  }

  return Z;
}


//-----------------------------------------------------------------------------
/**
 * Compute <P_N psi | P_N psi >, where P_N is the projector on the good neutron/proton number
 */
double PBCSProduct::calcProjectionNorm2(IsoType type)
{
  BCSProduct& state = *bcsState_;

  double res = -1.;
  if (type == IsoType::NEUTRON)
  {
    res = calcProjectionNorm2(state.vn_, N_);
  }
  else if (type == IsoType::PROTON)
  {
    res = calcProjectionNorm2(state.vp_, Z_);
  }
  else
  {
    throw logic_error(string(__FUNCTION__)+ " only suppports NEUTRON and PROTON isospin types");
    res  = calcProjectionNorm2(state.vn_, N_);
    res *= calcProjectionNorm2(state.vp_, Z_);
  }
  return res;
}


//-----------------------------------------------------------------------------
/**
 * Compute <P_N psi | P_N psi >, where P_N is the projector on the good neutron/proton number
 */
double PBCSProduct::calcProjectionNorm2(const arma::vec v, int nParticles)
{
  complex<double> overlap = 0.;
  double dTheta = M_PI / nTheta_;
  for (int l = 1; l < nTheta_+1; l++)
  {
    double theta = l * dTheta;
    complex<double> prod = 1.;
    for (unsigned int i = 0; i < v.n_rows; i++)
    {
      complex<double> exponent(0. , 2*theta);
      double ui = sqrt(1-v(i)*v(i));
      prod *= ui*ui + exp(exponent)*v(i)*v(i);
    }
    complex<double> exponent(0., -theta*nParticles);
    overlap += exp(exponent) * prod;
  }
  overlap /= nTheta_;

  return overlap.real();
}


//-----------------------------------------------------------------------------
/**
 * Compute the spatial density
 * \f[ \rho(r) = \sum_s \rho(rs) \f]
 */
void PBCSProduct::calcRho(arma::vec& rho, IsoType type)
{
  BCSProduct& state = *bcsState_;

  if (type == IsoType::NEUTRON)
  {
    rho = arma::zeros(space_->size());
    addRho(state.vn_, N_, state.nWaves_, state.nWavesBar_, rho);
  }
  else if (type == IsoType::PROTON)
  {
    rho = arma::zeros(space_->size());
    addRho(state.vp_, Z_, state.pWaves_, state.pWavesBar_, rho);
  }
  else
  {
    rho = arma::zeros(space_->size());
    addRho(state.vn_, N_, state.nWaves_, state.nWavesBar_, rho);
    addRho(state.vp_, Z_, state.pWaves_, state.pWavesBar_, rho);
  }
}


//-----------------------------------------------------------------------------
void PBCSProduct::addRho(const arma::vec& v,
                        int nParticles, 
                        arma::cx_cube waves, 
                        arma::cx_cube wavesBar, 
                        arma::vec& rho)
{
  // Compute the diagonal part of rho in the canonical basis
  arma::cx_vec rhoCanonical(v.n_rows);
  rhoCanonical.set_real( arma::zeros(v.n_rows) );
  rhoCanonical.set_imag( arma::zeros(v.n_rows) );
  double dTheta = M_PI / nTheta_;
  for (int l = 1; l < nTheta_+1; l++)
  {
    double theta = l * dTheta;
    for (unsigned int k = 0; k < v.n_rows; k++)
    { 
      complex<double> prod = 1.;
      for (unsigned int i =0; i < v.n_rows; i++)
      {
        if (i != k)
        {
          double vi = v(i);
          double ui = sqrt(1 - vi*vi);
          prod *= ui*ui + exp(complex<double>(0, 2*theta))*vi*vi;
        }
      }
      rhoCanonical(k) += v(k)*v(k) * exp( complex<double>(0., theta*(2-nParticles))) * prod;
    }
  }
  rhoCanonical *= 1. / nTheta_;

  // Transform back to space
  for (unsigned int iw = 0; iw < v.n_rows; iw++)
  {
    for (unsigned int is = 0; is < 2; is++)
    {
      for (int k = 0; k < space_->size(); k++)
      {
        double phiModulus = abs(waves(k, is, iw));
        rho(k) += rhoCanonical(iw).real() * phiModulus*phiModulus;

        phiModulus = abs(wavesBar(k, is, iw));
        rho(k) += rhoCanonical(iw).real() * phiModulus*phiModulus;
      }
    }
  }

  // Divide by the norm2
  double norm2 = calcProjectionNorm2(v, nParticles);
  rho /= norm2;
}


//-----------------------------------------------------------------------------
PtrS<BCSProduct> PBCSProduct::getBCSProduct()
{
  return bcsState_;
}
