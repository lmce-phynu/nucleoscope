#ifndef SPACE_H
#define SPACE_H

#include <iostream>

#include <armadillo>

// -----------------------------------------------------------------------------
/** \brief Information about space discretization
 * 
 */
class Space
{
  public:
    Space(int nx, double xmin, double dx);
    Space(int nx, int ny, int nz, 
          double xmin, double ymin, double zmin,
          double dx);
    Space(std::string meshFile);

    int index(double x, double y, double z);
    void coordinates(int id, double& x, double& y, double& z) const;
    int size();
    double dv();
    double integrate(const arma::vec& field);
    int ijk2GlobalIndex(int ix, int iy, int iz);
    arma::mat calcMeshPoints();

    arma::vec xGrid();
    arma::vec yGrid();
    arma::vec zGrid();

    arma::vec lagrangeFourierX(double x);
    arma::vec lagrangeFourierY(double y);
    arma::vec lagrangeFourierZ(double z);
    arma::vec lagrangeFourier1D(double x, double dx, int nx);
    arma::vec lagrangeFourier(double x, double y, double z);
    arma::mat lagrangeFourierDx();
    arma::mat lagrangeFourierDy();
    arma::mat lagrangeFourierDz();
    arma::cx_vec calcDx(const arma::cx_vec& f, arma::mat Dx);
    arma::cx_vec calcDy(const arma::cx_vec& f, arma::mat Dy);
    arma::cx_vec calcDz(const arma::cx_vec& f, arma::mat Dz);


    /// Mesh step
    double dx_;
    /// Number of cells in x dimension
    int nx_;
    /// Number of cells in y dimension
    int ny_;
    /// Number of cells in z dimension
    int nz_;
    /// Number of cells in x dimension
    double xmin_;
    /// Number of cells in y dimension
    double ymin_;
    /// Number of cells in z dimension
    double zmin_;

  private:
    arma::vec xGrid_;
    arma::vec yGrid_;
    arma::vec zGrid_;

    arma::mat lagrangeFourierD(int N, double dx);

};


#endif
