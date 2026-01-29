# Inputs/Outputs description

## Inputs

The main executable takes as only input a YAML file with the user options.
The content of this configuration file is described and documented in the
`examples/slater_o16.yml` example file.

Apart from this configuration file, the user should provide the wavefunction
under study. Supported wavefunction are Slater tensor products of
a neutron and a proton wavefunction. The factors involved are either
Slater determinants or BCS states projected on good particle numbers.
In both cases, only the mean-field wavefunction needs to be provided.
The expected format is the HDF5 version of the Saclay format 
that is documented [here](https://gitlab.com/regnier/Saclay_format).

## Outputs

The program will generate a series of files in the output directory 
specified in the user options. Let us describe here these outputs.

### fields.csv

This file contains the neutron, proton and total one-body local density 
of the Slater (resp. projected BCS) state in a csv format.

### Restart files

The files
* `config_XXX` with the Markov chain indice as a suffix,
* `estimators.csv`
contain quantities required to restart a calculation from an existing
result. If the output directory already contains a series of configurations
and estimators from a previous run with identical options, the new run
will start from the previous state of the Markov chain, sample new configurations
and stack the new results in the estimators.
These files should not be modified by the user.

### Configurations files

The files
* xn_XXX: Each line contains the x coordinate of the neutrons for one configuration
* yn_XXX: Each line contains the y coordinate of the neutrons for one configuration
* zn_XXX: Each line contains the z coordinate of the neutrons for one configuration
* sn_XXX: Each line contains the spin of the neutrons for one configuration
* xp_XXX: Same for protons
* yp_XXX: Same for protons
* zp_XXX: Same for protons
* sp_XXX: Same for protons
contain the stored configurations of the nucleons. 

The suffix is the index of the Markov chain that generated this sample.
This is the main result of the code and any observabe diagonal in the
space/intrinsic spin representation could be recompted from this data.
The convention for the spin is 0 = spin up, 1 = spin down.

### Observables files

In addition to sampling configurations, this code also implements estimators of the 
expectation value and standard deviation of a few observables along with storing
their sampled values.
Each line of the files `observables_XXX` corresponds to the value of several observables
for one stored configuration. The observables are given in the same order as 
the estimators provided in the standard output.

