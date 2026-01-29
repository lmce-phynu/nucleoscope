#ifndef STATE_H
#define STATE_H

#include<armadillo>

#include "defines.h"
#include "strtools.h"
#include "space.h"
#include "configuration.h"

// -----------------------------------------------------------------------------
/** \brief Mother class for space
 *
 */
class State
{
  public:
    State(PtrS<Space> space);
    virtual ~State();

    PtrS<Space> getSpace();

    virtual void calcRho(arma::vec& rho, IsoType type=IsoType::ISOSCALAR)=0;

  protected:
    /// Simulation box
    PtrS<Space> space_;
};

#endif
