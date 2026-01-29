#ifndef PARSERHDF5_H
#define PARSERHDF5_H

#include<H5Cpp.h>

#include<armadillo>

#include "defines.h"
#include "parser.h"
#include "bcsstate.h"
#include "slaterstate.h"

/** \brief Read wavefunctions in the Saclay format
 */
class ParserHDF5 : public Parser
{
public:
  ParserHDF5();

  PtrU<SlaterProduct> readSlaterProduct(std::string fileName,
                                int iFrame=-1);

  PtrU<BCSProduct> readBCSProduct(std::string fileName,
                                double cutoff,
                                Interpolation interp,
                                int iFrame=-1);

private:
  /// HDF5 compound type used for complex numbers
  H5::CompType complexType();

  PtrU<SlaterProduct> readSlaterProduct(H5::Group& root,
                                int iFrame=-1);

  PtrU<BCSProduct> readBCSProduct(H5::Group& root,
                                double cutoff,
                                Interpolation interp,
                                int iFrame=-1);

  PtrU<Space> readSpace(H5::Group& root);


  arma::vec readUV(H5::DataSet& dataSet, 
                   int iFrame=-1);

  void readPhi(H5::DataSet& dataSet,
                              int iFrame,
                              int iState,
                              int iWave,
                              arma::cx_cube& waves);

  unsigned int calcCutoffId(arma::vec sortedV2, double cutoff);
};

#endif
