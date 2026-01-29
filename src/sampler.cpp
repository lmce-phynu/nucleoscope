#include "sampler.h"

using namespace std;


//-----------------------------------------------------------------------------
Sampler::Sampler(int seed):
  generator_(seed)
{}


//-----------------------------------------------------------------------------
Sampler::~Sampler()
{}


//-----------------------------------------------------------------------------
void Sampler::initializeConfigWithSort(const Space& space,
                                        arma::vec rho,
                                        int N,
                                        int Z,
                                        Configuration& config)
{
  arma::uvec sortedId = arma::sort_index(rho, "descend");

  for (int ip = 0; ip < N; ip++)
  {
    space.coordinates(sortedId(ip), config.xn_(ip), config.yn_(ip), config.zn_(ip));
    config.sn_(ip) = ip%2;
  }
  for (int ip = 0; ip < Z; ip++)
  {
    space.coordinates(sortedId(ip), config.xp_(ip), config.yp_(ip), config.zp_(ip));
    config.sp_(ip) = ip%2;
  }
}

//-----------------------------------------------------------------------------
void Sampler::initializePairedConfigWithSort(const Space& space,
                                              arma::vec rho,
                                              int N,
                                              int Z,
                                              Configuration& config)
{
  arma::uvec sortedId = arma::sort_index(rho, "descend");
  double rhoCut = 0.5 * 0.2 * RHOSAT;
  unsigned int iCut = 0;
  while (iCut < rho.n_rows && rho(sortedId(iCut)) > rhoCut)
  {
    iCut++;
  }
  if (int(iCut) < N + Z)
  {
    throw logic_error(string(__FUNCTION__) +": not enough cells to contain all the nucleons");
  }

  std::shuffle(sortedId.memptr(), sortedId.memptr()+iCut, generator_);

  for (int k = 0; k < N/2; k++)
  {
    unsigned int spaceId = sortedId(k);
    space.coordinates(spaceId, config.xn_(2*k), config.yn_(2*k), config.zn_(2*k));
    config.sn_(2*k  ) = 0;

    config.xn_(2*k+1) = + config.xn_(2*k);
    config.yn_(2*k+1) = + config.yn_(2*k);
    config.zn_(2*k+1) = + config.zn_(2*k);
    config.sn_(2*k+1) = 1-config.sn_(2*k);
  }

  for (int k=0; k< Z/2; k++)
  {
    unsigned int spaceId = sortedId(N/2 + k);
    space.coordinates(spaceId, config.xp_(2*k), config.yp_(2*k), config.zp_(2*k));
    config.sp_(2*k) = 0;

    config.xp_(2*k+1) = + config.xp_(2*k);
    config.yp_(2*k+1) = + config.yp_(2*k);
    config.zp_(2*k+1) = + config.zp_(2*k);
    config.sp_(2*k+1) = 1-config.sp_(2*k);
  }
}

//-----------------------------------------------------------------------------
void Sampler::initializePairedConfigFromRho(const Space& space,
                                            arma::vec rho,
                                            int N,
                                            int Z,
                                            Configuration& config)
{
  double rhoCut = 0.5 * 0.05 * RHOSAT;
  arma::uvec isInternalCell = (rho >= rhoCut);
  int nInternalCells = arma::sum(isInternalCell);

  if (nInternalCells < N + Z)
  {
    throw logic_error(string(__FUNCTION__) +": not enough cells to contain all the nucleons");
  }

  arma::uvec internalCellsIds(nInternalCells);
  unsigned int index = 0;
  for (unsigned int i = 0; i < isInternalCell.n_rows; i++)
  {
    if (isInternalCell(i) > 0.5)
    {
      internalCellsIds(index) = i;
      index += 1;
    }
  }

  std::shuffle(internalCellsIds.memptr(), internalCellsIds.memptr()+nInternalCells, generator_);

  for (int k = 0; k < N/2; k++)
  {
    unsigned int spaceId = internalCellsIds(2*k);
    space.coordinates(spaceId, config.xn_(2*k), config.yn_(2*k), config.zn_(2*k));
    config.sn_(2*k  ) = 0;

    spaceId = internalCellsIds(2*k+1);
    space.coordinates(spaceId, config.xn_(2*k+1), config.yn_(2*k+1), config.zn_(2*k+1));
    config.sn_(2*k+1) = 1;
  }

  for (int k=0; k< Z/2; k++)
  {
    unsigned int spaceId = internalCellsIds(N + 2*k);
    space.coordinates(spaceId, config.xp_(2*k), config.yp_(2*k), config.zp_(2*k));
    config.sp_(2*k) = 0;

    spaceId = internalCellsIds(N + 2*k+1);
    space.coordinates(spaceId, config.xp_(2*k+1), config.yp_(2*k+1), config.zp_(2*k+1));
    config.sp_(2*k+1) = 1;
  }
}


//-----------------------------------------------------------------------------
void Sampler::initializeConfigFromFile(std::string fileName,
                                       Configuration& config)
{
  ifstream in(fileName);
  if (!in)
  {
    ostringstream s;
    s<<"Cannot open file: "<<fileName;
    throw logic_error(s.str());
  }

  config.load(in);
}


