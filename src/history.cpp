#include "history.h"

using namespace std;

// -----------------------------------------------------------------------------
History::History(std::string oFile):
  oFile_(oFile),
  n_cols_(0),
  n_rows_(0)
{
}


// -----------------------------------------------------------------------------
void History::increment(arma::mat observables)
{
  n_cols_ = observables.n_cols;
  n_rows_ += observables.n_rows;

  ofstream out(oFile_, ios::app);
  observables.save(out, arma::raw_ascii);
}


// -----------------------------------------------------------------------------
void History::dumpInfo()
{
  ofstream info(oFile_+"_info.yml");
  info<<"n_columns: "<<n_cols_<<endl;
  info<<"n_rows:    "<<n_rows_<<endl;
}

