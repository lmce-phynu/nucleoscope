#include "metropolisslater.h"

using namespace std;

//-----------------------------------------------------------------------------
MetropolisSlater::MetropolisSlater(PtrS<SlaterProduct> state,
                                   Dictionary config,
                                   arma::vec rho):
  Sampler(config.getInt("seed")),
  state_(state),
  config_(state->getN(), state->getZ()),
  Mn_(state->getN(), state->getN()),
  Mp_(state->getZ(), state->getZ()),
  stepWidth_(config.getDouble("step_width")),
  spinFlipRate_(config.getDouble("spin_flip_rate")),
  jump_(config.getDouble("jump")),
  iter_(0),
  acceptedN_(0),
  acceptedP_(0)
{
  cout<<"Create metropolis with seed "<<config.getInt("seed")<<endl;
}


//-----------------------------------------------------------------------------
/*
 * Assumes that the number of cells in the box is bigger than the number of particles
 */
void MetropolisSlater::initialize(const Dictionary& userConfig, 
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

    initializeConfigWithSort(space, 
                              rho,
                              state_->getN(),
                              state_->getZ(),
                              config_);
  }


  // Compute the matrices and proba
  state_->calcMn(config_, Mn_);
  logProbaN_ = 2*arma::log_det(Mn_).real();
  state_->calcMp(config_, Mp_);
  logProbaP_ = 2*arma::log_det(Mp_).real();
}


//-----------------------------------------------------------------------------
/*
 * Sample several configurations from the Slater state.
 */
void MetropolisSlater::sample(ConfigurationList& configs)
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
void MetropolisSlater::oneStepNeutron()
{
  Configuration newConfig = config_;

  // Sample one neutron
  // std::uniform_int_distribution<> neutronSampler(0, state_->getN()-1);
  // int iNeutron =  neutronSampler(generator_);
  int iNeutron = iter_%state_->getN();


  // Perturbate its position
  std::normal_distribution<double> gaussianSampler(0, stepWidth_);
  newConfig.xn_(iNeutron) += gaussianSampler(generator_);
  newConfig.yn_(iNeutron) += gaussianSampler(generator_);
  newConfig.zn_(iNeutron) += gaussianSampler(generator_);

  // Perturbate its spin
  std::uniform_real_distribution<> uniformSampler(0., 1.0);
  double u = uniformSampler(generator_);
  if (u < spinFlipRate_)
  {
    newConfig.sn_(iNeutron) = 1 - config_.sn_(iNeutron);
  }

  // Compute new matrix and proba
  arma::cx_mat newMn = Mn_;
  newMn.row(iNeutron) = state_->calcMnRow(newConfig, iNeutron);
  double newLogProba = 2*arma::log_det(newMn).real();

  // The Metrpolis step
  double logR = newLogProba - logProbaN_;
  if (logR > 0.)
  {
    config_    = newConfig;
    Mn_        = newMn;
    logProbaN_ = newLogProba;
    acceptedN_ ++;
  }
  else 
  {
    u = uniformSampler(generator_);
    if (log(u) < logR)
    {
      config_    = newConfig;
      Mn_        = newMn;
      logProbaN_ = newLogProba;
      acceptedN_ ++;
    }
  }
}


//-----------------------------------------------------------------------------
/*
 * Make one metropolis iteration for the protons
 */
void MetropolisSlater::oneStepProton()
{
  Configuration newConfig = config_;

  // Sample one proton
  // std::uniform_int_distribution<> nucleonSampler(0, state_->getZ()-1);
  // int iProton =  nucleonSampler(generator_);
  int iProton = iter_%state_->getZ();

  // Perturbate its position
  std::normal_distribution<double> gaussianSampler(0, stepWidth_);
  newConfig.xp_(iProton) += gaussianSampler(generator_);
  newConfig.yp_(iProton) += gaussianSampler(generator_);
  newConfig.zp_(iProton) += gaussianSampler(generator_);

  // Perturbate its spin
  std::uniform_real_distribution<> uniformSampler(0., 1.0);
  double u = uniformSampler(generator_);
  if (u < spinFlipRate_)
  {
    newConfig.sp_(iProton) = 1 - config_.sp_(iProton);
  }

  // Compute new matrix and proba
  arma::cx_mat newMp = Mp_;
  newMp.row(iProton) = state_->calcMpRow(newConfig, iProton);
  double newLogProba = 2*arma::log_det(newMp).real();

  // The Metrpolis step
  double logR = newLogProba - logProbaP_;
  if (logR > 0.)
  {
    config_    = newConfig;
    Mp_        = newMp;
    logProbaP_ = newLogProba;
    acceptedP_ ++;
  }
  else 
  {
    u = uniformSampler(generator_);
    if (log(u) < logR)
    {
      config_    = newConfig;
      Mp_        = newMp;
      logProbaP_ = newLogProba;
      acceptedP_ ++;
    }
  }
}


//-----------------------------------------------------------------------------
double MetropolisSlater::getAcceptanceRate(bool isProton)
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
int MetropolisSlater::getIter()
{
  return iter_;
}


//-----------------------------------------------------------------------------
void MetropolisSlater::dumpInfo(ostream& out)
{
  out<<"MetropolisSlater aN="<<getAcceptanceRate(0);
  out<<" aP="<<getAcceptanceRate(1);
}


//-----------------------------------------------------------------------------
Configuration MetropolisSlater::createEmptyConfiguration()
{
  int N = state_->getN();
  int Z = state_->getZ();
  return Configuration(N, Z);
}


//-----------------------------------------------------------------------------
ConfigurationList MetropolisSlater::createEmptyConfigurationList(unsigned int size)
{
  int N = state_->getN();
  int Z = state_->getZ();
  return ConfigurationList(N, Z, size);
}


//-----------------------------------------------------------------------------
void MetropolisSlater::save(ostream& out)
{
  config_.save(out);
}

