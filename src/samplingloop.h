#ifndef SAMPLINGLOOP_H
#define SAMPLINGLOOP_H

#include <armadillo> 

#include "defines.h"
#include "strtools.h"
#include "slaterstate.h"
#include "dictionary.h"
#include "configurationlist.h"
#include "observable.h"
#include "estimator.h"
#include "history.h"
#include "sampler.h"

//-----------------------------------------------------------------------------
/**
 * Loop that samples configurations and compute estimators
 */
class SamplingLoop
{
  public:
    SamplingLoop(PtrS<Sampler> sampler,
                 std::vector< PtrS<Observable> > observables,
                 std::vector< PtrS<Estimator> > estimators,
                 Dictionary config,
                 int id=0);

    void initialize(const std::map<std::string, arma::vec>& densities);
    void runOneBatch(int ib);
    double getAcceptanceRate();
    int getId();

  private:
    Dictionary userConfig_;

    /// The loop id (to manage several loops)
    int id_;

    int nBatch_;
    int batchSize_;
    int burnIn_;
    ConfigurationList batch_;

    /// Flag to dump configurations on disk
    bool saveConfigs_;
    /// The configuration sampler
    PtrS<Sampler>          sampler_;
    /// A list of observalbes to estimate
    std::vector< PtrS<Observable> > observables_;
    /// A buffer to store the values of the observables for one batch
    arma::mat                       obsBuffer_; //O_ij = observable_j(config_i)
    /// A list of estimators to increment
    std::vector< PtrS<Estimator> >  estimators_;
    /// A manager of the history of all observables
    History observablesHistory_;

    /// Spin and positions history
    History xnHistory_;
    History ynHistory_;
    History znHistory_;
    History snHistory_;

    History xpHistory_;
    History ypHistory_;
    History zpHistory_;
    History spHistory_;

    void calcObservables(ConfigurationList& configs);
    void dumpEstimators();
};

#endif
