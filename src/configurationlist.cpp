#include "configurationlist.h"

// -----------------------------------------------------------------------------
ConfigurationList::ConfigurationList(int N, int Z, int size):
  xn_(size, N),
  yn_(size, N),
  zn_(size, N),
  sn_(size, N),
  xp_(size, Z),
  yp_(size, Z),
  zp_(size, Z),
  sp_(size, Z),
  logProba_(size)
{
}


// -----------------------------------------------------------------------------
unsigned int ConfigurationList::size()
{
  return xn_.n_rows;
}



// -----------------------------------------------------------------------------
void ConfigurationList::set(int i, const Configuration& config)
{
  xn_.row(i) = config.xn_;
  yn_.row(i) = config.yn_;
  zn_.row(i) = config.zn_;
  sn_.row(i) = config.sn_;

  xp_.row(i) = config.xp_;
  yp_.row(i) = config.yp_;
  zp_.row(i) = config.zp_;
  sp_.row(i) = config.sp_;

  logProba_(i) = config.logProba_;
}


// -----------------------------------------------------------------------------
void ConfigurationList::get(int i, Configuration& config)
{
  config.xn_ = xn_.row(i) ; 
  config.yn_ = yn_.row(i) ; 
  config.zn_ = zn_.row(i) ; 
  config.sn_ = sn_.row(i) ; 
                          
  config.xp_ = xp_.row(i) ; 
  config.yp_ = yp_.row(i) ; 
  config.zp_ = zp_.row(i) ; 
  config.sp_ = sp_.row(i) ; 

  config.logProba_ = logProba_(i);
}

