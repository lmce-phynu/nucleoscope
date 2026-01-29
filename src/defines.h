#ifndef DEFINES_H
#define DEFINES_H

#include <memory>

#define VERSION "dev"
#define PROJECT "NuSample"

/** \brief Shortcut for std shared pointers
 */
template<typename T>
using PtrS = std::shared_ptr<T>;

/** \brief Shortcut for std unique pointers
 */
template<typename T>
using PtrU = std::unique_ptr<T>;

/** \brief Hbar constant \f[ 10^{-21} \f] MeV.s
 */
#define HBARRE 0.658211928 

/** \brief Nuclear saturation density in fm^-3
 */
#define RHOSAT 0.16

enum class IsoType {
  NEUTRON,    // n
  PROTON,     // p
  ISOSCALAR,  // n + p
  ISOVECTOR   // n - p
};

/** \brief Types of spatial interpolation
 */
enum class Interpolation{
  CONSTANT,   // Constant within a cell
  LINEAR,     // Linear within a cell
  EXACT       // Exact Lagrange-Fourier evaluation
};

#endif
