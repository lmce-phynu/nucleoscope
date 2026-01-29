#ifndef SPACETEST_H 
#define SPACETEST_H

#include "catch2/catch_test_macros.hpp"
#include "catch2/catch_approx.hpp"

#include <armadillo>

#include "space.h"

using namespace std;

//------------------------------------------------------------------------------
class SpaceTest
{
};

//------------------------------------------------------------------------------
TEST_CASE_METHOD(SpaceTest, "Space/calcDx", "[unit],[Space]" )
{
  Space space(4, 4, 4, 
              -2., -2., -2.,
              1.);
  // Space space(8, 8, 8, 
  //             -2., -2., -2.,
  //             0.5);

  arma::cx_vec f(space.size());
  arma::cx_vec dfTarget(space.size());

  arma::vec xGrid = space.xGrid();
  double k = 0.5;

  int id = 0;
  for (int iz = 0; iz < space.nz_; iz++)
  {
    for (int iy = 0; iy < space.ny_; iy++)
    {
      for (int ix = 0; ix < space.nx_; ix++)
      {
        double x = xGrid(ix);
        double a  = 2*M_PI * k * (x-xGrid(0)) / space.nx_;
        double da = 2*M_PI * k / space.nx_;
        f(id)        = sin(a);
        dfTarget(id) = da * cos(a);
        id++;
      }
    }
  }

  arma::mat Dx    = space.lagrangeFourierDx();
  arma::cx_vec df = space.calcDx(f, Dx);

  CHECK( arma::norm(df - dfTarget) / arma::norm(dfTarget) < 1e-15 );
}


//------------------------------------------------------------------------------
TEST_CASE_METHOD(SpaceTest, "Space/calcDy", "[unit],[Space]" )
{
  Space space(4, 4, 4, 
              -2., -2., -2.,
              1.);
  // Space space(8, 8, 8, 
  //             -2., -2., -2.,
  //             0.5);

  arma::cx_vec f(space.size());
  arma::cx_vec dfTarget(space.size());

  arma::vec grid = space.yGrid();
  double k = 0.5;

  int id = 0;
  for (int iz = 0; iz < space.nz_; iz++)
  {
    for (int iy = 0; iy < space.ny_; iy++)
    {
      for (int ix = 0; ix < space.nx_; ix++)
      {
        double y = grid(iy);
        double a  = 2*M_PI * k * (y-grid(0)) / space.ny_;
        double da = 2*M_PI * k / space.ny_;
        f(id)        = sin(a);
        dfTarget(id) = da * cos(a);
        id++;
      }
    }
  }

  arma::mat D     = space.lagrangeFourierDy();
  arma::cx_vec df = space.calcDy(f, D);

  CHECK( arma::norm(df - dfTarget) / arma::norm(dfTarget) < 1e-15 );
}


//------------------------------------------------------------------------------
TEST_CASE_METHOD(SpaceTest, "Space/calcDz", "[unit],[Space]" )
{
  Space space(4, 4, 4, 
              -2., -2., -2.,
              1.);
  // Space space(8, 8, 8, 
  //             -2., -2., -2.,
  //             0.5);

  arma::cx_vec f(space.size());
  arma::cx_vec dfTarget(space.size());

  arma::vec grid = space.zGrid();
  double k = 0.5;

  int id = 0;
  for (int iz = 0; iz < space.nz_; iz++)
  {
    for (int iy = 0; iy < space.ny_; iy++)
    {
      for (int ix = 0; ix < space.nx_; ix++)
      {
        double z = grid(iz);
        double a  = 2*M_PI * k * (z-grid(0)) / space.nz_;
        double da = 2*M_PI * k / space.nz_;
        f(id)        = sin(a);
        dfTarget(id) = da * cos(a);
        id++;
      }
    }
  }

  arma::mat D     = space.lagrangeFourierDz();
  arma::cx_vec df = space.calcDz(f, D);

  CHECK( arma::norm(df - dfTarget) / arma::norm(dfTarget) < 1e-15 );
}

#endif
