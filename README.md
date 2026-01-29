# NucleoScope

This C++ code implements a Monte Carlo sampler of nucleons configurations given a many-body nuclear state.
Currently supported states are tensor products of neutrons and protons
* Slater determinants,
* Barden-Cooper-Schrieffer states (fully paired) projected on a good number of particles.

Enjoy sampling nucleons !

## Documentation

The article 
[A. Bernard *et al.*, Fluctuation of fission observables investigated with a Monte Carlo method, (2026)](https://arxiv.org/abs/2601.18488)
explains the physics problem tackled by this code along with the numerical methods
and convergence.

You will find additional pieces of documentation regarding the usage of the code itself 
in the `docs` directory. Some input examples may also be found in `examples`.

## Requirements

* g++ with a working OpenMP framework
* CMake: a software build system  (<https://cmake.org/>)
* Armadillo (version>12.6): a linear algebra library (<https://arma.sourceforge.net>)
* HDF5: a data storage format and its implementation (<https://www.hdfgroup.org/solutions/hdf5>)

## Install

This project uses a cmake build. The installation takes two steps.

1/ Configuration step

    mkdir build
    cd build
    cmake ..

This copies the required source files in the build directory,
looks for dependencies location on your computer and creates
a default 'CMakeCache.txt' file in the 'build' directory. This file 
contains all the compilation options a user may want to tweak.

You will need to edit this file and indicate the two paths to 
the Armadillo library and include directory. This should look like:

    ARMADILLO_INCDIR:PATH=/my/path/to/armadillo/include
    ARMADILLO_LIBDIR:PATH=/my/path/to/armadillo/library

The include directory should contains a `armadillo` file. The library directory
should contain a `libarmadillo.so` file.

You may edit other compilation options such as the compiler, compilation
flags and so on. The default options correspond to a release (fast execution) build.

For Mac users you may also want to change the compiler
by editing the `CMAKE_CXX_COMPILER` flag.

2/ Compilation step

After tuning the `CMakeCache.txt` file save it and run:

    cmake ..
    make

This will produce the main binary file `./src/nscope`.

## Tests

This project contains a suite of tests (unitary and integration)
based on Catch2 (<https://github.com/catchorg/Catch2>).
To build the tests from the 'build' directory

    make tests

To run the unit test suite from the 'build' directory

    ./tests/src/tests

## Authors

D. Regnier, A. Bernard, J. Newsome

For any question about this code, do not hesitate to send an email to <david.regnier@cea.fr>

## Contributing

### Project layout

This project follows the **pitchfork** project layout convention 
(<https://github.com/vector-of-bool/pitchfork/tree/develop>).
We choose
- a merged header placement,
- separate test placements.
Please stick to this convention in your contributions.

### Testing

New contributions shall only be merged if they come with 
a consistent set of unitary tests. Have a look at the 
`tests/src` directory to see how testing is implemented in 
this project.

### Todo

Here are some ideas if you are willing to improve this project.

* Improve the format of the outputs (go to HDF5)
* Implement a unit test for the derivatives of a function
* Implement more efficient Markov chains (e.g. the DE-Metropolis algorithm)
* Change single-particle states storage order in SlaterProduct

