#include "space.h"

using namespace std;

// -----------------------------------------------------------------------------
/*
 * Create a cubic space
 */
Space::Space(int nx, double xmin, double dx):
  dx_(dx),
  nx_(nx),
  ny_(nx),
  nz_(nx),
  xmin_(xmin),
  ymin_(xmin),
  zmin_(xmin)
{
  double x0 = xmin_ + dx_/2;
  xGrid_ = arma::linspace(x0, x0 + (nx_-1) * dx_, nx_);
  double y0 = ymin_ + dx_/2;
  yGrid_ = arma::linspace(y0, y0 + (ny_-1) * dx_, ny_);
  double z0 = zmin_ + dx_/2;
  zGrid_ = arma::linspace(z0, z0 + (nz_-1) * dx_, nz_);
}


// -----------------------------------------------------------------------------
/*
 * Create a cubic space
 */
Space::Space(int nx, int ny, int nz, 
             double xmin, double ymin, double zmin,
             double dx):
  dx_(dx),
  nx_(nx),
  ny_(ny),
  nz_(nz),
  xmin_(xmin),
  ymin_(ymin),
  zmin_(zmin)
{
  double x0 = xmin_ + dx_/2;
  xGrid_ = arma::linspace(x0, x0 + (nx_-1) * dx_, nx_);
  double y0 = ymin_ + dx_/2;
  yGrid_ = arma::linspace(y0, y0 + (ny_-1) * dx_, ny_);
  double z0 = zmin_ + dx_/2;
  zGrid_ = arma::linspace(z0, z0 + (nz_-1) * dx_, nz_);
}


// -----------------------------------------------------------------------------
/*
 * Create space from file containing:
 * nx   ny   nz 
 * xmin ymin zmin 
 * dx   dy   dz
 */
Space::Space(string meshFile)
{
  arma::mat data;
  data.load(meshFile);

  nx_   = data(0,0);
  ny_   = data(0,1);
  nz_   = data(0,2);
  xmin_ = data(1,0);
  ymin_ = data(1,1);
  zmin_ = data(1,2);
  dx_   = data(2,0);

  double x0 = xmin_ + dx_/2;
  xGrid_ = arma::linspace(x0, x0 + (nx_-1) * dx_, nx_);
  double y0 = ymin_ + dx_/2;
  yGrid_ = arma::linspace(y0, y0 + (ny_-1) * dx_, ny_);
  double z0 = zmin_ + dx_/2;
  zGrid_ = arma::linspace(z0, z0 + (nz_-1) * dx_, nz_);
}


// -----------------------------------------------------------------------------
int Space::size()
{
  return nx_ * ny_ * nz_;
}


// -----------------------------------------------------------------------------
/*
 * Return -1 if outside of the simulation box
 */
int Space::index(double x, double y, double z)
{
  int ix = (x - xmin_) / dx_;
  if (ix < 0 || ix >= nx_)
  {
    return -1;
  }

  int iy = (y - ymin_) / dx_;
  if (iy < 0 || iy >= ny_)
  {
    return -1;
  }

  int iz = (z - zmin_) / dx_;
  if (iz < 0 || iz >= nz_)
  {
    return -1;
  }

  return ijk2GlobalIndex(ix, iy, iz);
}

// -----------------------------------------------------------------------------
int Space::ijk2GlobalIndex(int ix, int iy, int iz)
{
  return iz*(ny_*nx_) + iy*(nx_) + ix;
}

// -----------------------------------------------------------------------------
void Space::coordinates(int id, double& x, double& y, double& z) const
{
  int iz  = id / (ny_*nx_);
  int res = id % (ny_*nx_);
  int iy  = res / nx_;
  int ix  = res % nx_;

  x = xmin_ + dx_/2. + ix*dx_;
  y = ymin_ + dx_/2. + iy*dx_;
  z = zmin_ + dx_/2. + iz*dx_;
}


// -----------------------------------------------------------------------------
double Space::dv()
{
  return dx_*dx_*dx_;
}


// -----------------------------------------------------------------------------
double Space::integrate(const arma::vec& f)
{
  return arma::accu(f) * dv();
}


// -----------------------------------------------------------------------------
arma::vec Space::xGrid()
{
  return xGrid_;
}


// -----------------------------------------------------------------------------
arma::vec Space::yGrid()
{
  return yGrid_;
}


// -----------------------------------------------------------------------------
arma::vec Space::zGrid()
{
  return zGrid_;
}


// -----------------------------------------------------------------------------
arma::vec Space::lagrangeFourier1D(double x, double dx, int N)
{
  arma::vec xVal          = ( x - xGrid() ) / dx;
  for (int i = 0; i < N; i++)
  {
    if (abs(xVal(i)) < 1e-14)
    {
      arma::vec lagrange = arma::zeros(xVal.n_rows);
      lagrange(i) = 1.0;
      return lagrange;
    }
  }

  arma::vec lagrange = arma::sin( M_PI * xVal );
  lagrange /= N * arma::sin( M_PI/N * xVal);
  return lagrange;
}


// -----------------------------------------------------------------------------
arma::vec Space::lagrangeFourierX(double x)
{
  return lagrangeFourier1D(x, dx_, nx_);
}


// -----------------------------------------------------------------------------
arma::vec Space::lagrangeFourierY(double y)
{
  return lagrangeFourier1D(y, dx_, ny_);
}


// -----------------------------------------------------------------------------
arma::vec Space::lagrangeFourierZ(double z)
{
  return lagrangeFourier1D(z, dx_, nz_);
}


// -----------------------------------------------------------------------------
/**
 * Return value of all lagrange functions at a given point.
 */
arma::vec Space::lagrangeFourier(double x, double y, double z)
{
  arma::vec lagrangeX = lagrangeFourierX(x);
  arma::vec lagrangeY = lagrangeFourierY(y);
  arma::vec lagrangeZ = lagrangeFourierZ(z);

  arma::vec lagrange(nx_ * ny_ * nz_);
  int globalId = 0;
  for (int iz = 0; iz < nz_; iz++)
  {
    double tmpZ = lagrangeZ(iz);
    for (int iy = 0; iy < ny_; iy++)
    {
      double tmpZY = tmpZ * lagrangeY(iy);
      for (int ix = 0; ix < nx_; ix++)
      {
        lagrange(globalId) = tmpZY * lagrangeX(ix);
        globalId++;
      }
    }
  }

  return lagrange;
}


// -----------------------------------------------------------------------------
/**
 * See eq. 3.234 of D. Baye, Phys. Rep. 565 (2015)
 */
arma::mat Space::lagrangeFourierD(int N, double dx)
{
  arma::mat D = arma::zeros(N, N);
  for (int i = 0; i < N; i++)
  {
    for (int j = 0; j < N; j++)
    {
      if (i == j)
      {
        D(i,j) = 0.;
      }
      else
      {
        D(i,j)  = M_PI / N / dx;
        D(i,j) /= sin(M_PI * (i-j) / N );
        D(i,j) *= pow(-1, i-j);
      }
    }
  }
  return D;
}


// -----------------------------------------------------------------------------
arma::mat Space::lagrangeFourierDx()
{
  return lagrangeFourierD(nx_, dx_);
}


// -----------------------------------------------------------------------------
arma::mat Space::lagrangeFourierDy()
{
  return lagrangeFourierD(ny_, dx_);
}


// -----------------------------------------------------------------------------
arma::mat Space::lagrangeFourierDz()
{
  return lagrangeFourierD(nz_, dx_);
}


// -----------------------------------------------------------------------------
arma::cx_vec Space::calcDx(const arma::cx_vec& f, arma::mat Dx)
{
  arma::cx_vec df = arma::zeros<arma::cx_vec> (size());

  // int id = 0;
  for (int iz = 0; iz < nz_; iz++)
  {
    for (int iy = 0; iy < ny_; iy++)
    {
      for (int ix = 0; ix < nx_; ix++)
      {
        for (int ipx = 0; ipx < nx_; ipx++)
        {
          int id  = ijk2GlobalIndex(ix, iy, iz);
          int idp = ijk2GlobalIndex(ipx, iy, iz);
          df(id) += Dx(ix, ipx) * f(idp);
        }
        // id++;
      }
    }
  }
  return df;
}


// -----------------------------------------------------------------------------
arma::cx_vec Space::calcDy(const arma::cx_vec& f, arma::mat Dy)
{
  arma::cx_vec df = arma::zeros<arma::cx_vec> (size());

  int id = 0;
  for (int iz = 0; iz < nz_; iz++)
  {
    for (int iy = 0; iy < ny_; iy++)
    {
      for (int ix = 0; ix < nx_; ix++)
      {
        for (int ipy = 0; ipy < ny_; ipy++)
        {
          int idp = ijk2GlobalIndex(ix, ipy, iz);
          df(id) += Dy(iy, ipy) * f(idp);
        }
        id++;
      }
    }
  }
  return df;
}

// -----------------------------------------------------------------------------
arma::cx_vec Space::calcDz(const arma::cx_vec& f, arma::mat Dz)
{
  arma::cx_vec df = arma::zeros<arma::cx_vec> (size());

  int id = 0;
  for (int iz = 0; iz < nz_; iz++)
  {
    for (int iy = 0; iy < ny_; iy++)
    {
      for (int ix = 0; ix < nx_; ix++)
      {
        for (int ipz = 0; ipz < nz_; ipz++)
        {
          int idp = ijk2GlobalIndex(ix, iy, ipz);
          df(id) += Dz(iz, ipz) * f(idp);
        }
        id++;
      }
    }
  }
  return df;
}


// -----------------------------------------------------------------------------
/**
 * Returns a three column matrix containing the x,y,z of each mesh point
 */
arma::mat Space::calcMeshPoints()
{
  arma::mat meshPoints(size(), 3);
  int id = 0;
  for (int iz = 0; iz < nz_; iz++)
  {
    for (int iy = 0; iy < ny_; iy++)
    {
      for (int ix = 0; ix < nx_; ix++)
      {
        meshPoints(id, 0) = xGrid_(ix);
        meshPoints(id, 1) = yGrid_(iy);
        meshPoints(id, 2) = zGrid_(iz);
        id++;
      }
    }
  }

  return meshPoints;
}

