 # Overwrite the init values choosen by CMake
set(CMAKE_BUILD_TYPE_INIT Release)
set(CMAKE_CXX_FLAGS_RELEASE_INIT
  "-O3 -march=native -funroll-loops -DNDEBUG")
set(CMAKE_CXX_FLAGS_RELWITHDEBINFO_INIT
  "-O2 -g -fno-omit-frame-pointer -lineinfo -DNDEBUG")

