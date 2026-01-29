#ifndef MASTERLOOP_H
#define MASTERLOOP_H

#include <armadillo> 

#include "defines.h"
#include "dictionary.h"
#include "observable.h"
#include "samplingloop.h"
#include "estimator.h"

//-----------------------------------------------------------------------------
/**
 * A loop to govern them all
 */
class MasterLoop
{
  public:
    MasterLoop(Dictionary config);

    void initialize();
    void run();

  private:
    /// A dictionary containing the user options
    Dictionary config_;
    /// The many-body state under study
    PtrS<State> state_;
    /// List of observable of interst to compute for each config
    std::vector< PtrS<Observable> > observables_;
    /// A list of shared estimators to be incremented by all the loops
    std::vector< PtrS<Estimator> > estimators_;
    /// List of independent sampling loops
    std::vector< PtrS<SamplingLoop> > samplingLoops_;

    void initializeState();
    void initializeObservables(const std::map<std::string, arma::vec>& densities);
    void initializeSamplingLoops(const std::map<std::string, arma::vec>& densities);
    void initializeEstimators();

    PtrS<SamplingLoop> createOneSamplingLoop(Dictionary config,
                                             int id,
                                             const std::map<std::string, arma::vec>& densities);
};

#endif
