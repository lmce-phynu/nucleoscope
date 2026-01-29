#include "metropolisprojectedbcs.h"

using namespace std;

//-----------------------------------------------------------------------------
MetropolisProjectedBCS::MetropolisProjectedBCS(PtrS<PBCSProduct> state,
                                               int N,
                                               int Z,
                                               Dictionary config,
                                               arma::vec rho):
  Sampler(config.getInt("seed")),
  N_(N),
  Z_(Z),
  state_(state),
  config_(N, Z),
  stepWidth_(config.getDouble("step_width")),
  spinFlipRate_(config.getDouble("spin_flip_rate")),
  jump_(config.getDouble("jump")),
  iter_(0),
  acceptedN_(0),
  acceptedP_(0),
  interpolation_(state->getBCSProduct()->getInterpolation())
{
  cout<<"Create MetropolisProjectedBCS with seed "<<config.getInt("seed")<<endl;
}


//-----------------------------------------------------------------------------
/*
 * Assumes that the number of cells in the box is much larger than the number of particles
 */
void MetropolisProjectedBCS::initialize(const Dictionary& userConfig, 
                                        int id, 
                                        arma::vec rho)
{
  if (userConfig.getBool("restart"))
  {
    string outputDir = userConfig.getStr("output");
    initializeConfigFromFile(outputDir+"/config_"+strtools::toStr(id), config_);
  }
  else
  {
    // Initialize config by filling highest one-body density cells
    Space space = *state_->getSpace();
    if (int(rho.n_rows) != space.size())
    {
      int spaceSize = space.size();
      rho = arma::zeros(spaceSize);
      state_->calcRho(rho);
    }

    initializePairedConfigFromRho(space,
                                  rho,
                                  N_,
                                  Z_,
                                  config_);
  }

  // Evaluate the wavefunctions at the position of the nucleons
  Space space = *state_->getSpace();
  PtrS<BCSProduct> bcsState = state_->getBCSProduct();

  int basisSize = bcsState->un_.n_rows;
  PhiN_    = arma::cx_mat(basisSize, N_);
  PhiBarN_ = arma::cx_mat(basisSize, N_);

  arma::vec spaceBasis;
  for (int i = 0; i < N_; i++)
  {
    if (interpolation_ == Interpolation::EXACT)
    {
      spaceBasis = space.lagrangeFourier(config_.xn_(i), 
                                         config_.yn_(i),
                                         config_.zn_(i));
    }
    PhiN_.col(i) = bcsState->calcPhiN(config_.xn_(i), 
                                      config_.yn_(i),
                                      config_.zn_(i),
                                      config_.sn_(i),
                                      spaceBasis);
    PhiBarN_.col(i) = bcsState->calcPhiBarN(config_.xn_(i), 
                                            config_.yn_(i),
                                            config_.zn_(i),
                                            config_.sn_(i),
                                            spaceBasis);
  }

  basisSize = bcsState->up_.n_rows;
  PhiP_    = arma::cx_mat(basisSize, Z_);
  PhiBarP_ = arma::cx_mat(basisSize, Z_);
  for (int i = 0; i < Z_; i++)
  {
    if (interpolation_ == Interpolation::EXACT)
    {
      spaceBasis = space.lagrangeFourier(config_.xp_(i), 
                                         config_.yp_(i),
                                         config_.zp_(i));
    }
    PhiP_.col(i) = bcsState->calcPhiP(config_.xp_(i), 
                                      config_.yp_(i),
                                      config_.zp_(i),
                                      config_.sp_(i),
                                      spaceBasis);
    PhiBarP_.col(i) = bcsState->calcPhiBarP(config_.xp_(i), 
                                            config_.yp_(i),
                                            config_.zp_(i),
                                            config_.sp_(i),
                                            spaceBasis);
  }

  // Compute the Z matrices and proba
  Zn_ = state_->calcZMatN(PhiN_, PhiBarN_);
  logProbaN_ = calcLogProba(Zn_);

  Zp_ = state_->calcZMatP(PhiP_, PhiBarP_);
  logProbaP_ = calcLogProba(Zp_);
}


//-----------------------------------------------------------------------------
/*
 * Sample several configurations from the ProjectedBCS state.
 */
void MetropolisProjectedBCS::sample(ConfigurationList& configs)
{
  for (unsigned int i = 0; i < configs.size(); i++)
  {
    // Progress the Markov chain
    for (int j = 0; j < jump_; j++)
    {
      oneStepNeutron();
      oneStepProton();
      iter_++;
    }

    // Store the current configuration
    config_.logProba_ = logProbaN_ + logProbaP_;
    configs.set(i, config_);
  }
}


//-----------------------------------------------------------------------------
/*
 * Make one metropolis iteration for the neutrons
 */
void MetropolisProjectedBCS::oneStepNeutron()
{
  std::uniform_real_distribution<> uniformSampler(0., 1.0);

  Configuration newConfig = config_;
  arma::cx_mat newPhiN    = PhiN_;
  arma::cx_mat newPhiBarN = PhiBarN_;
  arma::cx_mat newZn = Zn_;

  int nPerturbations = 1;
  for (int k = 0; k < nPerturbations; k++)
  {
  // Sample one neutron
  std::uniform_int_distribution<> neutronSampler(0, N_-1);
  int iNeutron =  neutronSampler(generator_);
  // int iNeutron = (iter_*nPerturbations+k)%N_;

  // Perturbate its position
  std::normal_distribution<double> gaussianSampler(0., stepWidth_);
  newConfig.xn_(iNeutron) += gaussianSampler(generator_);
  newConfig.yn_(iNeutron) += gaussianSampler(generator_);
  newConfig.zn_(iNeutron) += gaussianSampler(generator_);

  // Perturbate its spin
  double u = uniformSampler(generator_);
  if (u < spinFlipRate_)
  {
    newConfig.sn_(iNeutron) = 1 - config_.sn_(iNeutron);
  }

  // Evaluate the spatial basis if needed
  Space space = *state_->getSpace();
  arma::vec spaceBasis;
  if (interpolation_ == Interpolation::EXACT)
  {
    spaceBasis = space.lagrangeFourier(newConfig.xn_(iNeutron), 
                                       newConfig.yn_(iNeutron),
                                       newConfig.zn_(iNeutron));
  }

  // Re-evaluate its canonical wavefunctions
  PtrS<BCSProduct> bcsState = state_->getBCSProduct();
  newPhiN.col(iNeutron)    = bcsState->calcPhiN(newConfig.xn_(iNeutron),
                                         newConfig.yn_(iNeutron),
                                         newConfig.zn_(iNeutron),
                                         newConfig.sn_(iNeutron),
                                         spaceBasis);
  newPhiBarN.col(iNeutron) = bcsState->calcPhiBarN(newConfig.xn_(iNeutron),
                                         newConfig.yn_(iNeutron),
                                         newConfig.zn_(iNeutron),
                                         newConfig.sn_(iNeutron),
                                         spaceBasis);

  // Compute new matrix and proba
  for (unsigned int j = iNeutron+1; j < Zn_.n_rows; j++)
  {
    newZn(iNeutron, j) = state_->calcZBarNij(newPhiN, newPhiBarN, iNeutron, j);
    newZn(j, iNeutron) = - newZn(iNeutron, j);
  }
  for (int i = 0; i < iNeutron; i++)
  {
    newZn(i, iNeutron) = state_->calcZBarNij(newPhiN, newPhiBarN, i, iNeutron);
    newZn(iNeutron, i) = - newZn(i, iNeutron);
  }

  } // end fork

  double newLogProba = calcLogProba(newZn);

  // The Metropolis step
  double logR = newLogProba - logProbaN_;
  if (logR > 0.)
  {
    config_    = newConfig;
    PhiN_      = newPhiN;
    PhiBarN_   = newPhiBarN;
    Zn_        = newZn;
    logProbaN_ = newLogProba;
    acceptedN_ ++;
  }
  else 
  {
    double u = uniformSampler(generator_);
    if (log(u) < logR)
    {
      config_    = newConfig;
      PhiN_      = newPhiN;
      PhiBarN_   = newPhiBarN;
      Zn_        = newZn;
      logProbaN_ = newLogProba;
      acceptedN_ ++;
    }
  }
}


//-----------------------------------------------------------------------------
/*
 * Make one metropolis iteration for the protons
 */
void MetropolisProjectedBCS::oneStepProton()
{
  std::uniform_real_distribution<> uniformSampler(0., 1.0);

  Configuration newConfig = config_;
  arma::cx_mat newPhiP    = PhiP_;
  arma::cx_mat newPhiBarP = PhiBarP_;
  arma::cx_mat newZp = Zp_;

  // Sample one proton
  int nPerturbations = 1;
  for (int k = 0; k < nPerturbations; k++)
  {
    // int iProton = (iter_*nPerturbations + k)%Z_;
    std::uniform_int_distribution<> nucleonSampler(0, Z_-1);
    int iProton =  nucleonSampler(generator_);

    // Perturbate its position
    std::normal_distribution<double> gaussianSampler(0., stepWidth_);
    newConfig.xp_(iProton) += gaussianSampler(generator_);
    newConfig.yp_(iProton) += gaussianSampler(generator_);
    newConfig.zp_(iProton) += gaussianSampler(generator_);

    // Perturbate its spin
    double u = uniformSampler(generator_);
    if (u < spinFlipRate_)
    {
      newConfig.sp_(iProton) = 1 - config_.sp_(iProton);
    }

    // Evaluate the spatial basis if needed
    Space space = *state_->getSpace();
    arma::vec spaceBasis;
    if (interpolation_ == Interpolation::EXACT)
    {
      spaceBasis = space.lagrangeFourier(newConfig.xp_(iProton), 
                                         newConfig.yp_(iProton),
                                         newConfig.zp_(iProton));
    }

    // Re-evaluate its canonical wavefunctions
    PtrS<BCSProduct> bcsState = state_->getBCSProduct();
    newPhiP.col(iProton)    = bcsState->calcPhiP(newConfig.xp_(iProton),
                                                 newConfig.yp_(iProton),
                                                 newConfig.zp_(iProton),
                                                 newConfig.sp_(iProton),
                                                 spaceBasis);
    newPhiBarP.col(iProton) = bcsState->calcPhiBarP(newConfig.xp_(iProton),
                                                  newConfig.yp_(iProton),
                                                  newConfig.zp_(iProton),
                                                  newConfig.sp_(iProton),
                                                  spaceBasis);
    // Compute new matrix and proba
    for (unsigned int j = iProton+1; j < Zp_.n_rows; j++)
    {
      newZp(iProton, j) = state_->calcZBarPij(newPhiP, newPhiBarP, iProton, j);
      newZp(j, iProton) = - newZp(iProton, j);
    }
    for (int i = 0; i < iProton; i++)
    {
      newZp(i, iProton) = state_->calcZBarPij(newPhiP, newPhiBarP, i, iProton);
      newZp(iProton, i) = - newZp(i, iProton);
    }
  } // end for perturbations

  double newLogProba = calcLogProba(newZp);

  // The Metrpolis step
  double logR = newLogProba - logProbaP_;
  if (logR > 0.)
  {
    config_    = newConfig;
    PhiP_      = newPhiP;
    PhiBarP_   = newPhiBarP;
    Zp_        = newZp;
    logProbaP_ = newLogProba;
    acceptedP_ ++;
  }
  else 
  {
    double u = uniformSampler(generator_);
    if (log(u) < logR)
    {
      config_    = newConfig;
      PhiP_      = newPhiP;
      PhiBarP_   = newPhiBarP;
      Zp_        = newZp;
      logProbaP_ = newLogProba;
      acceptedP_ ++;
    }
  }
}


//-----------------------------------------------------------------------------
double MetropolisProjectedBCS::getAcceptanceRate(bool isProton)
{
  double a = -1.;
  if (isProton)
  {
    a = double(acceptedP_) / iter_;
  }
  else 
  {
    a = double(acceptedN_) / iter_;
  }
  return a;
}



//-----------------------------------------------------------------------------
int MetropolisProjectedBCS::getIter()
{
  return iter_;
}


//-----------------------------------------------------------------------------
void MetropolisProjectedBCS::dumpInfo(ostream& out)
{
  out<<"MetropolisProjectedBCS aN="<<getAcceptanceRate(0);
  out<<" aP="<<getAcceptanceRate(1);
}


//-----------------------------------------------------------------------------
Configuration MetropolisProjectedBCS::createEmptyConfiguration()
{
  return Configuration(N_, Z_);
}


//-----------------------------------------------------------------------------
ConfigurationList MetropolisProjectedBCS::createEmptyConfigurationList(unsigned int size)
{
  return ConfigurationList(N_, Z_, size);
}


//-----------------------------------------------------------------------------
double MetropolisProjectedBCS::calcLogProba(const arma::cx_mat& Z)
{
  // return log( abs(arma::det(Z)) ); // implementation that can lead to  -inf
  return arma::log_det(Z).real(); // better implementation
}


//-----------------------------------------------------------------------------
void MetropolisProjectedBCS::save(ostream& out)
{
  config_.save(out);
}



