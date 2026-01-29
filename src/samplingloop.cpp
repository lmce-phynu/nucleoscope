#include "samplingloop.h"

using namespace std;

//-----------------------------------------------------------------------------
SamplingLoop::SamplingLoop(PtrS<Sampler> sampler, 
             std::vector< PtrS<Observable> > observables,
             std::vector< PtrS<Estimator> > estimators,
             Dictionary config,
             int id):
  userConfig_(config),
  id_(id),
  nBatch_(config.getDouble("n_batch")),
  batchSize_(config.getDouble("batch_size")),
  batch_(0, 0, 0),
  burnIn_(config.getDouble("burn_in_batches")),
  saveConfigs_(config.getBool("save_configurations")),
  sampler_(sampler),
  observables_(observables),
  obsBuffer_(batchSize_, observables.size()),
  estimators_(estimators),
  observablesHistory_(config.getStr("output")+"/observables_"+strtools::toStr(id)),
  xnHistory_(config.getStr("output")+"/xn_"+strtools::toStr(id)),
  ynHistory_(config.getStr("output")+"/yn_"+strtools::toStr(id)),
  znHistory_(config.getStr("output")+"/zn_"+strtools::toStr(id)),
  snHistory_(config.getStr("output")+"/sn_"+strtools::toStr(id)),
  xpHistory_(config.getStr("output")+"/xp_"+strtools::toStr(id)),
  ypHistory_(config.getStr("output")+"/yp_"+strtools::toStr(id)),
  zpHistory_(config.getStr("output")+"/zp_"+strtools::toStr(id)),
  spHistory_(config.getStr("output")+"/sp_"+strtools::toStr(id))
{
  if (estimators_.size() != observables_.size())
  {
    throw logic_error("SamplingLoop: we should have the same number of estimators and observables");
  }
}


//-----------------------------------------------------------------------------
void SamplingLoop::initialize(const std::map<std::string, arma::vec>& densities)
{
  // Initialize the sampler
  sampler_->initialize(userConfig_, id_, densities.at("rho"));

  batch_  = sampler_->createEmptyConfigurationList(batchSize_);
}


//-----------------------------------------------------------------------------
/**
 * Sample a batch of configurations
 */
void SamplingLoop::runOneBatch(int ib)
{
  sampler_->sample(batch_);

  if (ib >= burnIn_)
  {
    // Dump positions and spins
    if (saveConfigs_)
    {
      xnHistory_.increment(batch_.xn_);
      ynHistory_.increment(batch_.yn_);
      znHistory_.increment(batch_.zn_);
      snHistory_.increment(batch_.sn_);
      xpHistory_.increment(batch_.xp_);
      ypHistory_.increment(batch_.yp_);
      zpHistory_.increment(batch_.zp_);
      spHistory_.increment(batch_.sp_);

      xnHistory_.dumpInfo();
      ynHistory_.dumpInfo();
      znHistory_.dumpInfo();
      snHistory_.dumpInfo();
      xpHistory_.dumpInfo();
      ypHistory_.dumpInfo();
      zpHistory_.dumpInfo();
      spHistory_.dumpInfo();
    }

    // Compute and dump observables
    calcObservables(batch_);
    observablesHistory_.increment(obsBuffer_);
    observablesHistory_.dumpInfo();

    // Increment the estimators
    for (unsigned int j = 0; j < obsBuffer_.n_cols; j++)
    {
      estimators_[j]->increment(obsBuffer_.col(j));
    }
  }

  // Print info
  #pragma omp critical
  {
    Configuration lastConfig = sampler_->createEmptyConfiguration();
    batch_.get(batchSize_-1, lastConfig);
    cout<<"chain "<<id_<<"  batch "<<setw(8)<<ib<<"  last log proba = "<<scientific<<lastConfig.logProba_<<endl;
    cout<<"chain "<<id_<<"  batch "<<setw(8)<<ib<<"  ";
    sampler_->dumpInfo(cout);
    cout<<endl;
  }

  // Dump loop data (for restart)
  string outputDir = userConfig_.getStr("output");
  ofstream out(outputDir + "/config_" + strtools::toStr(id_));
  sampler_->save(out);
}


//-----------------------------------------------------------------------------
/**
 * Compute all observables for all configurations of the batch
 */
void SamplingLoop::calcObservables(ConfigurationList& configs)
{
  for (unsigned int j = 0; j < observables_.size(); j++)
  {
    obsBuffer_.col(j) = observables_[j]->meanList(configs);
  }
}


//-----------------------------------------------------------------------------
int SamplingLoop::getId()
{
  return id_;
}
