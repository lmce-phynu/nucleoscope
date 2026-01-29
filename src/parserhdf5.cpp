#include "parserhdf5.h" 

#include "tools.h"

using namespace std;

//------------------------------------------------------------------------------
ParserHDF5::ParserHDF5(): Parser()
{
}


//--------------------------------------------------------------------
/**
 * The HDF5 composite type used for complex.
 * This type is compatible with h5py.
 */
H5::CompType ParserHDF5::complexType()
{
  struct complex_t {
      double r;
      double i;
  };

  H5::CompType t(sizeof(complex_t));
  t.insertMember("r", HOFFSET(complex_t, r), H5::PredType::NATIVE_DOUBLE);
  t.insertMember("i", HOFFSET(complex_t, i), H5::PredType::NATIVE_DOUBLE);
  return t;
}


//------------------------------------------------------------------------------
PtrU<Space> ParserHDF5::readSpace(H5::Group& group)
{
  H5::Attribute a;

  double nx, ny, nz;
  a = group.openAttribute("nx");
  a.read(H5::PredType::NATIVE_DOUBLE, &nx);
  a = group.openAttribute("ny");
  a.read(H5::PredType::NATIVE_DOUBLE, &ny);
  a = group.openAttribute("nz");
  a.read(H5::PredType::NATIVE_DOUBLE, &nz);

  double dx, dy, dz;
  a = group.openAttribute("dx");
  a.read(H5::PredType::NATIVE_DOUBLE, &dx);
  a = group.openAttribute("dy");
  a.read(H5::PredType::NATIVE_DOUBLE, &dy);
  a = group.openAttribute("dz");
  a.read(H5::PredType::NATIVE_DOUBLE, &dz);

  double xmin, ymin, zmin;
  bool min_bound_exists = (H5Aexists(group.getId(), "xmin") > 0);
  if (min_bound_exists)
  {
    a = group.openAttribute("xmin");
    a.read(H5::PredType::NATIVE_DOUBLE, &xmin);
    a = group.openAttribute("ymin");
    a.read(H5::PredType::NATIVE_DOUBLE, &ymin);
    a = group.openAttribute("zmin");
    a.read(H5::PredType::NATIVE_DOUBLE, &zmin);
  }
  else
  {
    xmin = -nx * dx / 2.;
    ymin = -ny * dy / 2.;
    zmin = -nz * dz / 2.;
  }

  // Create space
  PtrU<Space> space = make_unique<Space>(nx, ny, nz,
                                         xmin, ymin, zmin,
                                         dx);
  return space;
}


//------------------------------------------------------------------------------
PtrU<BCSProduct> ParserHDF5::readBCSProduct(std::string fileName, 
                              double cutoff,
                              Interpolation interp,
                              int iFrame)
{
  try 
  {
    // Open file
    unsigned int ioFlag = H5F_ACC_RDONLY;
    H5::H5File file(fileName.c_str(), ioFlag);

    return readBCSProduct(file, cutoff, interp, iFrame);
  }
  catch (H5::Exception& error) 
  {
    error.printErrorStack();
    ERROR("Unable to read file "+fileName)
  }
}


//------------------------------------------------------------------------------
PtrU<SlaterProduct> ParserHDF5::readSlaterProduct(std::string fileName, 
                              int iFrame)
{
  try 
  {
    // Open file
    unsigned int ioFlag = H5F_ACC_RDONLY;
    H5::H5File file(fileName.c_str(), ioFlag);

    return readSlaterProduct(file, iFrame);
  }
  catch (H5::Exception& error) 
  {
    error.printErrorStack();
    ERROR("Unable to read file "+fileName)
  }
}


//------------------------------------------------------------------------------
PtrU<BCSProduct> ParserHDF5::readBCSProduct(H5::Group& root,
                              double cutoff,
                              Interpolation interp,
                              int iFrame)
{
  H5::Group discretization = root.openGroup("discretization");
  PtrS<Space> space = readSpace(discretization);
  int spaceSize = space->size();

  PtrU<BCSProduct> statePtr = make_unique<BCSProduct>(space, interp);
  BCSProduct& state = *statePtr;

  // Neutron
  {
    // Load u,v
    H5::DataSet uSet = root.openDataSet("wavefunction/neutron/u");
    H5::DataSet vSet = root.openDataSet("wavefunction/neutron/v");
    arma::vec u = readUV(uSet, iFrame);
    arma::vec v = readUV(vSet, iFrame);

    // Sort by descending v2
    unsigned int size = v.n_rows;
    arma::vec v2 = v%v;
    arma::uvec sortedId = arma::sort_index(v2, "descend");

    arma::vec sortedV2 = arma::zeros(size);
    for (unsigned int i = 0; i < size; i++)
    {
      sortedV2(i) = v2(sortedId(i));
    }
    int iCutoff  = calcCutoffId(sortedV2, cutoff);

    // Store the u and v up to the cutoff
    unsigned int nPairs = iCutoff+1;
    state.un_ = arma::zeros(nPairs);
    state.vn_ = arma::zeros(nPairs);
    for (unsigned int ip = 0; ip < nPairs; ip++)
    {
      state.un_(ip)   = u(sortedId(ip));
      state.vn_(ip)   = v(sortedId(ip));
    }
    cout<<"BCSProduct: number of neutron pairs = "<<nPairs<<endl;

    // Read wavefunctions
    state.nWaves_   = arma::cx_cube(spaceSize, 2, nPairs);
    state.nWavesBar_= arma::cx_cube(spaceSize, 2, nPairs);
    state.nWaves_.zeros();
    state.nWavesBar_.zeros();

    for (unsigned int ip = 0; ip < nPairs; ip++)
    {
      H5::DataSet set = root.openDataSet("wavefunction/neutron/states");
      readPhi(set,
              iFrame,
              2*sortedId(ip),
              ip,
              state.nWaves_);
      readPhi(set,
              iFrame,
              2*sortedId(ip)+1,
              ip,
              state.nWavesBar_);
    }
  }
  // Proton
  {
    // Load u,v
    H5::DataSet uSet = root.openDataSet("wavefunction/proton/u");
    H5::DataSet vSet = root.openDataSet("wavefunction/proton/v");
    arma::vec u = readUV(uSet, iFrame);
    arma::vec v = readUV(vSet, iFrame);

    // Sort by descending v2
    unsigned int size = v.n_rows;
    arma::vec v2 = v%v;
    arma::uvec sortedId = arma::sort_index(v2, "descend");

    arma::vec sortedV2 = arma::zeros(size);
    for (unsigned int i = 0; i < size; i++)
    {
      sortedV2(i) = v2(sortedId(i));
    }
    int iCutoff  = calcCutoffId(sortedV2, cutoff);

    // Store the u and v up to the cutoff
    unsigned int nPairs = iCutoff+1;
    state.up_ = arma::zeros(nPairs);
    state.vp_ = arma::zeros(nPairs);
    for (unsigned int ip = 0; ip < nPairs; ip++)
    {
      state.up_(ip)   = u(sortedId(ip));
      state.vp_(ip)   = v(sortedId(ip));
    }
    cout<<"BCSProduct: number of proton pairs = "<<nPairs<<endl;

    // Read wavefunctions
    state.pWaves_   = arma::cx_cube(spaceSize, 2, nPairs);
    state.pWavesBar_= arma::cx_cube(spaceSize, 2, nPairs);
    state.pWaves_.zeros();
    state.pWavesBar_.zeros();

    for (unsigned int ip = 0; ip < nPairs; ip++)
    {
      H5::DataSet set = root.openDataSet("wavefunction/proton/states");
      readPhi(set,
              iFrame,
              2*sortedId(ip),
              ip,
              state.pWaves_);
      readPhi(set,
              iFrame,
              2*sortedId(ip)+1,
              ip,
              state.pWavesBar_);
    }
  }

  return statePtr;
}


//------------------------------------------------------------------------------
PtrU<SlaterProduct> ParserHDF5::readSlaterProduct(H5::Group& root,
                              int iFrame)
{
  H5::Group discretization = root.openGroup("discretization");
  PtrS<Space> space = readSpace(discretization);
  int spaceSize = space->size();

  PtrU<SlaterProduct> statePtr = make_unique<SlaterProduct>(space);
  SlaterProduct& state = *statePtr;

  // Neutron
  {
    H5::DataSet set = root.openDataSet("wavefunction/neutron/states");
    H5::DataSpace dataSpace = set.getSpace();
    int rank                = dataSpace.getSimpleExtentNdims();
    hsize_t dims[rank];
    dataSpace.getSimpleExtentDims(dims, NULL);

    if (rank != 6)
    {
      ERROR("Unexpected rank for the states tensor");
    }
    int nFrames = dims[0];
    int nStates = dims[1];
    int ns      = dims[2]; // should be 2
    int nz      = dims[3];
    int ny      = dims[4];
    int nx      = dims[5];
    
    int spaceSize = nx*ny*nz;
    
    // Select hyperslab
    hsize_t count[rank];
    count[0] = 1; // read 1 frame
    for (int i = 1; i < rank; i++)
    {
      count[i] = dims[i];
    }

    int modulo = ((iFrame % nFrames) + nFrames) % nFrames;
    hsize_t offset[rank];
    offset[0] = modulo;
    for (int i = 1; i < rank; i++)
    {
      offset[i] = 0;
    }
    dataSpace.selectHyperslab(H5S_SELECT_SET, count, offset);

    // Read wavefunctions
    state.neutronWaveFunctions_ = arma::cx_cube(nStates, 2, spaceSize);
    state.neutronWaveFunctions_.zeros();

    arma::cx_cube buffer(spaceSize, 2, nStates);
    H5::DataSpace memSpace(rank, count);
    set.read(buffer.memptr(),
             complexType(),
             memSpace,
             dataSpace);

    for (int iw=0; iw < nStates; iw++)
    {
      for (int is=0; is<2; is++)
      {
        for (int i=0; i < spaceSize; i++)
        {
          state.neutronWaveFunctions_(iw, is, i) = buffer(i, is, iw);
        }
      }
    }

  }
  // Proton
  {
    H5::DataSet set = root.openDataSet("wavefunction/proton/states");
    H5::DataSpace dataSpace = set.getSpace();
    int rank                = dataSpace.getSimpleExtentNdims();
    hsize_t dims[rank];
    dataSpace.getSimpleExtentDims(dims, NULL);

    if (rank != 6)
    {
      ERROR("Unexpected rank for the states tensor");
    }
    int nFrames = dims[0];
    int nStates = dims[1];
    int ns      = dims[2]; // should be 2
    int nz      = dims[3];
    int ny      = dims[4];
    int nx      = dims[5];
    
    int spaceSize = nx*ny*nz;
    
    // Select hyperslab
    hsize_t count[rank];
    count[0] = 1; // read 1 frame
    for (int i = 1; i < rank; i++)
    {
      count[i] = dims[i];
    }

    int modulo = ((iFrame % nFrames) + nFrames) % nFrames;
    hsize_t offset[rank];
    offset[0] = modulo;
    for (int i = 1; i < rank; i++)
    {
      offset[i] = 0;
    }
    dataSpace.selectHyperslab(H5S_SELECT_SET, count, offset);

    // Read wavefunctions
    state.protonWaveFunctions_ = arma::cx_cube(nStates, 2, spaceSize);
    state.protonWaveFunctions_.zeros();

    arma::cx_cube buffer(spaceSize, 2, nStates);
    H5::DataSpace memSpace(rank, count);
    set.read(buffer.memptr(),
             complexType(),
             memSpace,
             dataSpace);

    for (int iw=0; iw < nStates; iw++)
    {
      for (int is=0; is<2; is++)
      {
        for (int i=0; i < spaceSize; i++)
        {
          state.protonWaveFunctions_(iw, is, i) = buffer(i, is, iw);
        }
      }
    }
  }

  return statePtr;
}


//------------------------------------------------------------------------------
arma::vec ParserHDF5::readUV(H5::DataSet& dataSet,
    int iFrame)
{
  // Retrieve dimensions
  H5::DataSpace dataSpace = dataSet.getSpace();
  int rank                = dataSpace.getSimpleExtentNdims();
  hsize_t dims[rank];
  dataSpace.getSimpleExtentDims(dims, NULL);

  if (rank != 2)
  {
    ERROR("Unexpected rank for the states tensor");
  }
  int nFrames = dims[0];
  int nStates = dims[1];

  // Select hyperslab corresponding to one frame
  hsize_t count[rank];
  count[0] = 1; // read 1 frame
  count[1] = nStates;               

  hsize_t offset[rank];
  int modulo = ((iFrame % nFrames) + nFrames) % nFrames;
  offset[0] = modulo;
  offset[1] = 0;

  dataSpace.selectHyperslab(H5S_SELECT_SET, count, offset);

  H5::DataSpace memSpace(rank, count);
  vector<complex<double> > u(nStates);
  dataSet.read(u.data(), 
            complexType(),
            memSpace,
            dataSpace);

  arma::vec uReal(u.size()/2);
  for (int i = 0; i < u.size()/2; i++)
  {
    uReal(i) = u.at(2*i).real();
    if (abs(u.at(2*i).imag() ) > 1e-12)
    {
      cout<<"WARNING: The u or v coefficients contains an imaginary part."<<endl;
      cout<<"         The imaginary part is not taken into account in the following calculations."<<endl;
    }
  }

  return uReal;
}


//------------------------------------------------------------------------------
void ParserHDF5::readPhi(H5::DataSet& dataSet,
                              int iFrame,
                              int iState,
                              int iWave,
                              arma::cx_cube& waves)
{
  // Retrieve dimensions
  H5::DataSpace dataSpace = dataSet.getSpace();
  int rank                = dataSpace.getSimpleExtentNdims();
  hsize_t dims[rank];
  dataSpace.getSimpleExtentDims(dims, NULL);

  if (rank != 6)
  {
    ERROR("Unexpected rank for the states tensor");
  }
  int nFrames = dims[0];
  int nStates = dims[1];
  int ns      = dims[2]; // should be 2
  int nz      = dims[3];
  int ny      = dims[4];
  int nx      = dims[5];

  // Select hyperslab
  hsize_t count[rank];
  count[0] = 1; // read 1 frame
  count[1] = 1; // read 1 state               
  for (int i = 2; i < rank; i++)
  {
    count[i] = dims[i];
  }

  int modulo = ((iFrame % nFrames) + nFrames) % nFrames;
  hsize_t offset[rank];
  offset[0] = modulo;
  offset[1] = iState;
  for (int i = 2; i < rank; i++)
  {
    offset[i] = 0;
  }
  dataSpace.selectHyperslab(H5S_SELECT_SET, count, offset);

  // Load data
  H5::DataSpace memSpace(rank, count);
  dataSet.read(waves.slice(iWave).memptr(),
                complexType(),
                memSpace,
                dataSpace);
}


//-----------------------------------------------------------------------------
unsigned int ParserHDF5::calcCutoffId(arma::vec sortedV2, double cutoff)
{
  arma::vec cumulativeV2 = arma::cumsum(sortedV2);
  unsigned int size = cumulativeV2.n_rows;
  double sum = cumulativeV2(size-1);
  unsigned int iCutoff = 0;
  while (iCutoff < cumulativeV2.n_rows-1)
  {
    if ( (sum - cumulativeV2(iCutoff)) / sum < cutoff )
    {
      break;
    }
    else
    {
      iCutoff++;
    }
  }

  return iCutoff;
}
