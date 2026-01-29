#-------------------------------------------------
# Define a config file that passes cmake variables
# (e.g. version number) to the code
configure_file(config.h.in  
               config.h)

#-------------------------------------------------
# Define compile rules for the project library
add_library(nucleoscope
  bcsstate.cpp
  dictionary.cpp
  configuration.cpp
  configurationlist.cpp
  coordinatemoment.cpp
  coulombinteraction.cpp
  estimator.cpp
  exceptions.cpp
  logproba.cpp
  history.cpp
  metropolisslater.cpp
  metropolisprojectedbcs.cpp
  multipolemoment.cpp
  observable.cpp
  masterloop.cpp
  parser.cpp
  parseryaml.cpp
  parserhdf5.cpp
  particlenumber.cpp
  pbcsstate.cpp
  qneck.cpp
  sampler.cpp
  samplingloop.cpp
  slaterstate.cpp
  space.cpp
  state.cpp
  squareradius.cpp
  strtools.cpp
  tools.cpp
       )

target_include_directories(nucleoscope PUBLIC 
  ${ARMADILLO_INCDIR}
  ${RYML_INCDIR}
  ${C4_INCDIR}
  ${HDF5_CXX_INCLUDE_DIRS})

target_compile_options(nucleoscope PUBLIC -fopenmp -DARMA_DONT_USE_OPENMP)

#-------------------------------------------------
# Define compile rules for the main
add_executable(nscope main.cpp)

target_link_libraries(nscope PUBLIC 
                      nucleoscope 
                      ryml 
                      ${HDF5_CXX_LIBRARIES}
                      ${ARMADILLO_LIBDIR}/libarmadillo.so
                      ${LAPACK_LIBRARIES}
                      ${BLAS_LIBRARIES}
                      stdc++fs
                    )
 
target_compile_options(nscope PUBLIC -fopenmp -DARMA_DONT_USE_OPENMP)
target_link_options(nscope PUBLIC -fopenmp)

target_include_directories(nscope PUBLIC 
                           ${PROJECT_BINARY_DIR}/src
                          )

