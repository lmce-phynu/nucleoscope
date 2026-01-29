#%Module1.0
set software "Nucleoscope"
set description "Nucleoscope"

prereq gnu/14.1.0
prereq mkl
prereq intel
prereq armadillo

set prefix "/ccc/scratch/cont001/ocre/newsomej/nucleoscope"
set libdir "$prefix/lib"
set incdir "$prefix/include"
set cxxflags "-I$incdir"
set ldflags "-L$libdir -lNucleoScope"

append-path LD_LIBRARY_PATH "$libdir"
