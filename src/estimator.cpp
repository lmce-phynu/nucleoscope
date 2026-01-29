#include <iomanip>

#include "estimator.h"

using namespace std;

//-----------------------------------------------------------------------------
Estimator::Estimator(string name):
  name_(name),
  count_(0.),
  sum_(0.),
  t_(0.)
{
}


//-----------------------------------------------------------------------------
Estimator::~Estimator()
{
}

//-----------------------------------------------------------------------------
double Estimator::count()
{
  return count_;
}

//-----------------------------------------------------------------------------
string Estimator::getName()
{
  return name_;
}


//-----------------------------------------------------------------------------
/**
 * Algorithm from G. S. Fishman, Monte Carlo (1996), p.67
 */
void Estimator::increment(arma::vec values)
{
  # pragma omp critical
  {
    for (unsigned int i = 0; i < values.n_rows; i++)
    {
      if (count_ > 0)
      {
        t_ += (1.-1./(count_+1)) * (values(i) - sum_/count_) * (values(i) - sum_/count_);
      }
      sum_   += values(i);
      count_ += 1;
    }
  }
}


//-----------------------------------------------------------------------------
/**
 * Estimate the mean of the series of incremented samples
 */
double Estimator::mean()
{
  return sum_ / count_;
}


//-----------------------------------------------------------------------------
/**
 * Estimate the variance of the series of incremented samples
 */
double Estimator::var()
{
  double var = 0;
  if (count_>1)
  {
    var = t_ / (count_-1);
  }
  return var;
}


//-----------------------------------------------------------------------------
/**
 * Estimate the standard deviation of incremented samples
 */
double Estimator::std()
{
  double v = var();
  int sign = -1 + 2*int(v>0);
  return sign * sqrt(abs(v));
}


//-----------------------------------------------------------------------------
/**
 * Estimate the standrad deviation of the estimator of the mean
 */
double Estimator::meanStd()
{
  double v = 0;
  if (count_>1)
  {
    v = var() / count_;
  }
  int sign = -1 + 2*int(v>0);
  return sign * sqrt(abs(v));
}


//-----------------------------------------------------------------------------
void Estimator::save(ostream& s)
{
  s<<scientific;
  s<<setprecision(15);

  s<<name_<<" ";
  s<<count_<<" ";
  s<<sum_<<" ";
  s<<t_<<endl;
}

//-----------------------------------------------------------------------------
void Estimator::load(istream& s)
{
  s>>name_;
  s>>count_;
  s>>sum_;
  s>>t_;
}

