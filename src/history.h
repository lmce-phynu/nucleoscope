#ifndef HISTORY_H
#define HISTORY_H

#include <armadillo>


// -----------------------------------------------------------------------------
/** \brief Manage the history of data series
 * Each row of the data corresponds to quantities computed on one event
 */
class History
{
  public:
    History(std::string oFile);

    void increment(arma::mat data);
    void dumpInfo();

  protected:
    /// File name
    std::string oFile_;
    /// Number of columns
    int n_cols_;
    /// Number of rows
    int n_rows_;
};

#endif
