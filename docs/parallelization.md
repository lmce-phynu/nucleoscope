# Parallelization

This code relies on OpenMP for the parallelization of loop over the independent 
Markov chains (the `n_sampling_loops` parameter in the input file).
For L Markov chains taking n=L threads should therefore approximately
divide the execution time by L. Any number smaller than L shall speed up
the run while numbers above L should give at best the behavior for n=L.

To choose the number of threads you should modify the `OMP_NUM_THREADS` environement variable
in the terminal. Example in bash:

        export OMP_NUM_THREADS=4

If armadillo is linked to OpenBlas (the default), the later may spawn unwanted threads that kills the 
performance. To avoid this you can restrict the number of threads for OpenBlas with:

        export OPENBLAS_NUM_THREADS=1

