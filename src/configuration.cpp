#include "configuration.h"

using namespace std;

// -----------------------------------------------------------------------------
Configuration::Configuration(int N, int Z):
  xn_(N),
  yn_(N),
  zn_(N),
  sn_(N),
  //
  xp_(Z),
  yp_(Z),
  zp_(Z),
  sp_(Z),
  logProba_(-1e100)
{
}


// -----------------------------------------------------------------------------
Configuration::Configuration(const Configuration& config):
  xn_(config.xn_),
  yn_(config.yn_),
  zn_(config.zn_),
  sn_(config.sn_),
  xp_(config.xp_),
  yp_(config.yp_),
  zp_(config.zp_),
  sp_(config.sp_),
  logProba_(config.logProba_)
{
}

// -----------------------------------------------------------------------------
Configuration& Configuration::operator=(const Configuration& config)
{
  xn_ = config.xn_;
  yn_ = config.yn_;
  zn_ = config.zn_;
  sn_ = config.sn_;

  xp_ = config.xp_;
  yp_ = config.yp_;
  zp_ = config.zp_;
  sp_ = config.sp_;

  logProba_ = config.logProba_;

  return *this;
}


// -----------------------------------------------------------------------------
void Configuration::save(ostream& s)
{
  s<<*this;
}


// -----------------------------------------------------------------------------
void Configuration::load(istream& s)
{
  int N;
  int Z;
  double logProba;
  string tmp;
  s>>tmp>>N;
  s>>tmp>>Z;
  s>>tmp>>logProba_;

  for (int i = 0; i < N; i++)
  {
    s>>xn_(i)>>yn_(i)>>zn_(i);
  }
  for (int i = 0; i < Z; i++)
  {
    s>>xp_(i)>>yp_(i)>>zp_(i);
  }
}


// -----------------------------------------------------------------------------
std::ostream& operator<<(std::ostream& os, const Configuration& config)
{
  os<<"N "<<config.xn_.n_cols<<endl;
  os<<"Z "<<config.xp_.n_cols<<endl;
  os<<"log_proba "<<config.logProba_<<endl;
  for (unsigned int i = 0; i < config.xn_.n_cols; i++)
  {
    os<<config.xn_(i)<<" "<<config.yn_(i)<<" "<<config.zn_(i)<<" "<<config.sn_(i)<<endl;
  }

  for (unsigned int i = 0; i < config.xp_.n_cols; i++)
  {
    os<<config.xp_(i)<<" "<<config.yp_(i)<<" "<<config.zp_(i)<<" "<<config.sn_(i)<<endl;
  }
  return os;
}


