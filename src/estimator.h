#ifndef ESTIMATOR_H
#define ESTIMATOR_H

#include <armadillo>

// -----------------------------------------------------------------------------
/** \brief Mother class for all estimators
 */
class Estimator
{
  public:
    Estimator(std::string name="");
    virtual ~Estimator();

    virtual void increment(arma::vec values);
    virtual double mean();
    virtual double var();
    virtual double std();
    virtual double meanStd();

    double count();
    std::string getName();

    void save(std::ostream& s);
    void load(std::istream& s);

  protected:
    /// Name
    std::string name_;
    /// Number of configs incremented
    double count_;
    /// Sum of the value of the observable over all incremented configs
    double sum_;
    /// Sum related to the variance
    double t_;
};

#endif
