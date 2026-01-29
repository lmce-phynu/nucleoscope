#include "masterloop.h"
#include "coulombinteraction.h"
#include "logproba.h"
#include "metropolisprojectedbcs.h"
#include "metropolisslater.h"
#include "particlenumber.h"
#include "squareradius.h"
#include "coordinatemoment.h"
#include "multipolemoment.h"
#include "qneck.h"
#include "bcsstate.h"
#include "parserhdf5.h"

using namespace std;

//-----------------------------------------------------------------------------
MasterLoop::MasterLoop(Dictionary config):
  config_(config)
{
}


//-----------------------------------------------------------------------------
void MasterLoop::initialize()
{
  // Load the state
  initializeState();

  // Compute densities
  map<string, arma::vec> densities;
  densities["rhon"] = arma::zeros(0);
  densities["rhop"] = arma::zeros(0);
  state_->calcRho(densities["rhon"], IsoType::NEUTRON);
  state_->calcRho(densities["rhop"], IsoType::PROTON);
  densities["rho"] = densities["rhon"] + densities["rhop"];

  if (config_.getBool("save_densities"))
  {
    Space& space = *state_->getSpace();
    arma::mat xyz = space.calcMeshPoints();

    arma::mat fields(space.size(), 6);
    fields.col(0) = xyz.col(0);
    fields.col(1) = xyz.col(1);
    fields.col(2) = xyz.col(2);
    fields.col(3) = densities["rhon"];
    fields.col(4) = densities["rhop"];
    fields.col(5) = densities["rho"];

    string outputDir = config_.getStr("output");

    arma::field<string> header(6);
    header(0) = "x [fm]";
    header(1) = "y [fm]";
    header(2) = "z [fm]";
    header(3) = "rho_neutron [fm^-3]";
    header(4) = "rho_proton  [fm^-3]";
    header(5) = "rho_total   [fm^-3]";
    string fileName = outputDir + "/fields.csv";
    fields.save( arma::csv_name(fileName, header) );
  }

  // Create list of observables
  initializeObservables(densities);

  // Create list of common estimators
  initializeEstimators();

  // Create sampling loops
  initializeSamplingLoops(densities);
}


//-----------------------------------------------------------------------------
void MasterLoop::run()
{
  // The sampling loop
  int nBatch = config_.getDouble("n_batch");
  for (int ib = 0; ib < nBatch; ib++)
  {
    // Every thread runs one batch
    #pragma omp parallel for
    for (unsigned int l = 0; l < samplingLoops_.size(); l++)
    {
      PtrS<SamplingLoop> loop = samplingLoops_.at(l);
      loop->runOneBatch(ib);
    }

    // Save estimators
    string outputDir = config_.getStr("output");
    ofstream out(outputDir+"/estimators.csv");
    for (auto estimator : estimators_)
    {
      estimator->save(out);
    }
  }

  // Dump estimators
  cout<<endl;
  cout<<"-------------------"<<endl;
  cout<<"Estimators"<<endl;
  cout<<"name           count   value      std_stat"<<endl;
  cout<<endl;
  for (unsigned int i = 0; i < estimators_.size(); i++)
  {
    PtrS<Estimator> estimator = estimators_[i];
    string label = "<"+estimator->getName()+">";
    cout<<setw(4)<<left<<i<<" ";
    cout<<setw(12)<<left<<label;
    cout<<right;
    cout<<setw(11)<<fixed<<setprecision(0)<<estimator->count()<<"  ";
    cout<<setw(11)<<setprecision(6)<<scientific<<showpos<<estimator->mean()<<"  ";
    cout<<scientific<<setprecision(6)<<showpos<<estimator->meanStd()<<endl;
    cout<<fixed<<noshowpos;
  }
  cout<<endl;
  for (unsigned int i = 0; i < estimators_.size(); i++)
  {
    PtrS<Estimator> estimator = estimators_[i];
    string label = "std("+estimator->getName()+")";
    cout<<setw(4)<<left<<i<<" ";
    cout<<setw(12)<<left<<label;
    cout<<right;
    cout<<setw(11)<<fixed<<setprecision(0)<<estimator->count()<<"  ";
    cout<<setw(11)<<setprecision(6)<<scientific<<showpos<<estimator->std()<<"  ";
    cout<<scientific<<setprecision(6)<<showpos<<""<<endl;
    cout<<fixed<<noshowpos;
  }
}


//-----------------------------------------------------------------------------
void MasterLoop::initializeState()
{
  std::string inputDir = config_.getStr("input");
  int N = config_.getInt("N");
  int Z = config_.getInt("Z");
  Dictionary stateDict = config_.getDict("state");
  string stateType = stateDict.getStr("type");

  if (stateType == "slater")
  {
    // state_ = std::make_shared<SlaterState>(N, Z, inputDir);
    ParserHDF5 parser;
    state_ = parser.readSlaterProduct(inputDir);
  }
  else if (stateType == "pbcs")
  {
    double cutoff    = stateDict.getDouble("basis_cutoff");
    int nTheta       = stateDict.getInt("n_gauge_angles");
    string interpStr = stateDict.getStr("interpolation");
    Interpolation interp;
    if (interpStr == "constant")
    {
      interp = Interpolation::CONSTANT;
    }
    else if (interpStr == "linear")
    {
      interp = Interpolation::LINEAR;
    }
    else if (interpStr == "exact")
    {
      interp = Interpolation::EXACT;
    }
    else
    {
      throw invalid_argument("Unknown interpolation type");
    }

    // PtrS<BCSProduct> bcsState = std::make_shared<BCSProduct>(inputDir, cutoff, interp);
    ParserHDF5 parser;
    PtrS<BCSProduct> bcsState = parser.readBCSProduct(inputDir, cutoff, interp);
    bcsState->calcDerivatives();

    state_ = make_shared<PBCSProduct>(bcsState, N, Z, nTheta);
  }
}


//-----------------------------------------------------------------------------
void MasterLoop::initializeObservables(const std::map<std::string, arma::vec>& densities)
{
  int N = config_.getInt("N");
  int Z = config_.getInt("Z");

  PtrS<Observable> ZTot  = std::make_shared<ParticleNumber>(IsoType::PROTON);
  PtrS<Observable> NTot  = std::make_shared<ParticleNumber>(IsoType::NEUTRON);
  PtrS<Observable> ATot  = std::make_shared<ParticleNumber>(IsoType::ISOSCALAR);

  PtrS<Observable> XCMn  = std::make_shared<CoordinateMoment>(1,0,0, 1./N, IsoType::NEUTRON, "XCMn");
  PtrS<Observable> YCMn  = std::make_shared<CoordinateMoment>(0,1,0, 1./N, IsoType::NEUTRON, "YCMn");
  PtrS<Observable> ZCMn  = std::make_shared<CoordinateMoment>(0,0,1, 1./N, IsoType::NEUTRON, "ZCMn");

  PtrS<Observable> XCMp  = std::make_shared<CoordinateMoment>(1,0,0, 1./Z, IsoType::PROTON,  "XCMp");
  PtrS<Observable> YCMp  = std::make_shared<CoordinateMoment>(0,1,0, 1./Z, IsoType::PROTON,  "YCMp");
  PtrS<Observable> ZCMp  = std::make_shared<CoordinateMoment>(0,0,1, 1./Z, IsoType::PROTON,  "ZCMp");

  PtrS<Observable> Q10n  = std::make_shared<MultipoleMoment>(1, 0, IsoType::NEUTRON);
  PtrS<Observable> Q10p  = std::make_shared<MultipoleMoment>(1, 0, IsoType::PROTON);
  PtrS<Observable> Q10t  = std::make_shared<MultipoleMoment>(1, 0, IsoType::ISOSCALAR);

  PtrS<Observable> Q20n  = std::make_shared<MultipoleMoment>(2, 0, IsoType::NEUTRON);
  PtrS<Observable> Q20p  = std::make_shared<MultipoleMoment>(2, 0, IsoType::PROTON);
  PtrS<Observable> Q20t  = std::make_shared<MultipoleMoment>(2, 0, IsoType::ISOSCALAR);

  PtrS<Observable> Q30n  = std::make_shared<MultipoleMoment>(3, 0, IsoType::NEUTRON);
  PtrS<Observable> Q30p  = std::make_shared<MultipoleMoment>(3, 0, IsoType::PROTON);
  PtrS<Observable> Q30t  = std::make_shared<MultipoleMoment>(3, 0, IsoType::ISOSCALAR);

  PtrS<Observable> Q40n  = std::make_shared<MultipoleMoment>(4, 0, IsoType::NEUTRON);
  PtrS<Observable> Q40p  = std::make_shared<MultipoleMoment>(4, 0, IsoType::PROTON);
  PtrS<Observable> Q40t  = std::make_shared<MultipoleMoment>(4, 0, IsoType::ISOSCALAR);

  PtrS<Observable> R2n   = std::make_shared<SquareRadius>(N, Z, IsoType::NEUTRON);
  PtrS<Observable> R2p   = std::make_shared<SquareRadius>(N, Z, IsoType::PROTON);
  PtrS<Observable> R2t   = std::make_shared<SquareRadius>(N, Z, IsoType::ISOSCALAR);

  PtrS<Observable> VCoul = std::make_shared<CoulombInteraction>();

  PtrS<Observable> logP    = std::make_shared<LogProba>();

  // Half space related observables
  double zSplit = config_.getDouble("z_split");
  function<double(double,double,double)> rightHalf = [=]
    ([[maybe_unused]] double x, [[maybe_unused]] double y, double z)
  {
    if (z > zSplit)
    {
      return 1.;
    }
    return 0.;
  };
  function<double(double,double,double)> leftHalf = [=](double x, double y, double z)
  {
    return 1. - rightHalf(x,y,z);
  };

  PtrS<Observable> ZR  = std::make_shared<ParticleNumber>(IsoType::PROTON,    rightHalf, "ZR");
  PtrS<Observable> NR  = std::make_shared<ParticleNumber>(IsoType::NEUTRON,   rightHalf, "NR");
  PtrS<Observable> AR  = std::make_shared<ParticleNumber>(IsoType::ISOSCALAR, rightHalf, "AR");
  PtrS<Observable> QN  = std::make_shared<QNeck>(zSplit);

  PtrS<Observable> VCoulLL = std::make_shared<CoulombInteraction>(leftHalf,  leftHalf,  "VCoulLL");
  PtrS<Observable> VCoulRR = std::make_shared<CoulombInteraction>(rightHalf, rightHalf, "VCoulRR");
  PtrS<Observable> VCoulLR = std::make_shared<CoulombInteraction>(leftHalf,  rightHalf, "VCoulLR");

  observables_.push_back(ZTot);
  observables_.push_back(NTot);
  observables_.push_back(ATot);
  observables_.push_back(ZR);
  observables_.push_back(NR);
  observables_.push_back(AR);
  observables_.push_back(XCMn);
  observables_.push_back(YCMn);
  observables_.push_back(ZCMn);
  observables_.push_back(XCMp);
  observables_.push_back(YCMp);
  observables_.push_back(ZCMp);
  observables_.push_back(Q10n);
  observables_.push_back(Q10p);
  observables_.push_back(Q10t);
  observables_.push_back(Q20n);
  observables_.push_back(Q20p);
  observables_.push_back(Q20t);
  observables_.push_back(Q30n);
  observables_.push_back(Q30p);
  observables_.push_back(Q30t);
  observables_.push_back(Q40n);
  observables_.push_back(Q40p);
  observables_.push_back(Q40t);
  observables_.push_back(R2n);
  observables_.push_back(R2p);
  observables_.push_back(R2t);
  observables_.push_back(VCoul);
  observables_.push_back(VCoulLL);
  observables_.push_back(VCoulRR);
  observables_.push_back(VCoulLR);
  observables_.push_back(QN);
  observables_.push_back(logP);

  Dictionary stateDict = config_.getDict("state");
  string stateType = stateDict.getStr("type");
  cout<<"-----------------------------"<<endl;
  cout<<"Observable deterministic mean ("<<stateType<<")"<<endl;
  cout<<setprecision(14)<<scientific<<showpos;
  for (unsigned int i = 0; i < observables_.size(); i++)
  {
    PtrS<Observable> obs = observables_[i];
    cout<<setw(4)<<left<<i<<" ";
    string label = "<"+obs->getName()+">";
    cout<<setw(23)<<left<<label;
    cout<<" = "<<obs->mean(state_, densities)<<endl;
  }
  cout<<fixed<<noshowpos;
  cout<<endl;
}


//-----------------------------------------------------------------------------
void MasterLoop::initializeSamplingLoops(const std::map<std::string, arma::vec>& densities)
{

  int nLoops = config_.getInt("n_sampling_loops");
  mt19937 randomGenerator;
  randomGenerator.seed(config_.getInt("seed"));

  for (int l = 0; l < nLoops; l++)
  {
    // Generate loop seed
    std::uniform_int_distribution<> isampler(0, int(1e6));
    int seed = isampler(randomGenerator);

    Dictionary lConfig = config_;
    lConfig.setInt("seed", seed);

    PtrS<SamplingLoop> loop = createOneSamplingLoop(lConfig, l, densities);
    loop->initialize(densities);
    samplingLoops_.push_back(loop);
  }
}

//-----------------------------------------------------------------------------
void MasterLoop::initializeEstimators()
{
  for (auto obs : observables_)
  {
    estimators_.push_back( make_shared<Estimator>(obs->getName()) );
  }

  if (config_.getBool("restart"))
  {
    string outputDir = config_.getStr("output");
    ifstream in(outputDir+"/estimators.csv");
    for (auto estimator : estimators_)
    {
      estimator->load(in);
    }
  }
}

//-----------------------------------------------------------------------------
PtrS<SamplingLoop> MasterLoop::createOneSamplingLoop(Dictionary config,
                                           int id,
                                           const std::map<std::string, arma::vec>& densities)
{
  Dictionary stateDict = config_.getDict("state");
  string stateType = stateDict.getStr("type");
  int N = config_.getInt("N");
  int Z = config_.getInt("Z");

  // Create the sampler
  PtrS<Sampler> sampler;
  if (stateType == "slater")
  {
    PtrS<SlaterProduct> state = static_pointer_cast<SlaterProduct>(state_);
    sampler = make_shared<MetropolisSlater>(state, 
                                            config,
                                            densities.at("rho"));
  }
  else if(stateType == "pbcs")
  {
    PtrS<PBCSProduct> state = static_pointer_cast<PBCSProduct>(state_);
    sampler = make_shared<MetropolisProjectedBCS>(state, 
                                                  N,
                                                  Z,
                                                  config,
                                                  densities.at("rho"));
  }
  else 
  {
    throw logic_error("MasterLoop::MasterLoop() unknown state type");
  }

  // Create a new sampling loop
  PtrS<SamplingLoop> loop = make_shared<SamplingLoop>(sampler,
                                                      observables_,
                                                      estimators_,
                                                      config,
                                                      id);
  return loop;
}
