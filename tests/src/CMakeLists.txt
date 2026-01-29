#-------------------------------------------------
# Define compile rules for tests
add_executable(tests 
  spacetest.cpp
  testutils.cpp
  )

target_include_directories(tests PUBLIC 
  ${PROJECT_SOURCE_DIR}/tests/src
  ${PROJECT_SOURCE_DIR}/src
  ${PROJECT_BINARY_DIR}/src
  ${PROJECT_SOURCE_DIR}/external/Catch2-devel/src
  ${PROJECT_BINARY_DIR}/external/Catch2-devel/generated-includes
  )

target_compile_options(tests PUBLIC -pthread -fopenmp -DARMA_DONT_USE_OPENMP)
target_link_options(tests PUBLIC -fopenmp)

target_link_libraries(tests PUBLIC 
                      nucleoscope 
                      ryml 
                      Catch2WithMain
                      ${ARMADILLO_LIB}
                      ${LAPACK_LIBRARIES}
                      ${BLAS_LIBRARIES}
                    )

