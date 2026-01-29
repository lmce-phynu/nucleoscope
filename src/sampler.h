#ifndef SAMPLER_H
#define SAMPLER_H

#include <random>
#include <iostream>

#include <armadillo>

#include "defines.h"
#include "dictionary.h"
#include "configuration.h"
#include "configurationlist.h"
#include "space.h"

// -----------------------------------------------------------------------------
/** \brief Mother class for samplers of configurations
 * 
 */
class Sampler
{
  public:
    Sampler(int seed);
    virtual ~Sampler();

    virtual void initialize(const Dictionary& userConfig, 
                            int id,
                            arma::vec rho=arma::zeros(0))=0;
    virtual void sample(ConfigurationList& configs)=0;

    virtual ConfigurationList createEmptyConfigurationList(unsigned int size)=0;
    virtual Configuration     createEmptyConfiguration()=0;

    virtual void dumpInfo(std::ostream& out)=0;
    virtual void save(std::ostream& out)=0;

    void initializePairedConfigFromRho(const Space& space,
                                   arma::vec rho,
                                   int N,
                                   int Z,
                                   Configuration& config);

    void initializeConfigFromFile(std::string fileName,
                                  Configuration& config);

    void initializePairedConfigWithSort(const Space& space,
                                   arma::vec rho,
                                   int N,
                                   int Z,
                                   Configuration& config);

    void initializeConfigWithSort(const Space& space,
                                   arma::vec rho,
                                   int N,
                                   int Z,
                                   Configuration& config);

  protected:
    /// The random number generator engine
    std::mt19937 generator_;

};

#endif
