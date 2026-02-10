# Nuclear Energies Program

This program uses a data file provided by the user to determine the best fit parameters for the 
semi-empirical mass formula.

The program then uses the found parameters to compute the binding energies for associated Z and 
N, and associated error from the semi-empirical mass formula.
The binding energies and errors are then written in the 'results.dat' file.
The program then determines the lowest binding energy per nucleon for each Z from 1 to 118, and 
writes the associated number of neutrons to 'results_advanced.dat'.
The program also determines the neutron dripline, by finding the maximum N for each Z from 1 to 118 
in which the separation energy is positive and nonzero.
The associated number of netrons is then written to the 'results_advanced.dat' file.

## File Descriptions
main.f90: main file calls subroutines read_exp_data, find_best_parameters and write_predictions to 
    read data from user file to calculate the best fit parameters, that would be printed to the terminal
    and used to calculate theoretical binding energies for the semi-empirical mass formula. The binding
    energies and theoretical error are written to a data file. the next subroutines called are stability,
    dripline and write_predicitons_advanced to determine the number of neutrons of the most stable isotope
    for each Z from 1 to 118 and the maximum number of neutrons for which the separation energy is postive.

read_write.f90: this file contains subroutines for reading data from user file, and stores as arrays to be used
    for computing the best parameters and binding energies. the other subroutines write the computed binding
    energies and number of neutrons to files.

nuclear_model.f90: constructs the alpha matrix and beta vector, defines the linear terms in the semi-empirical mass
    formula, uses subroutines in linear_algebra to solve the linear system, and find the best fit parameters
    to be used to compute the theoretical binding energies from the semi-empirical mass formula, and associated error.
    prints best parameters to screen, finds  the minimum binding energy per nucleon for stability and neutron drip line.

linear_algebra.f90: contains subroutines and functions for LU decompostion, matrix inversion and solving the linear
    equation: alpha * x  = beta

types.f90: file declaring variable types

plots_analysis.ipynb: takes data from 'results.dat' and 'results_advanced.dat' and plots
    the difference between theoretical and experimental binding energies against number of protons
    and number of neutrons, theoretical and experimental uncertainties are also plotted against number of 
    protons the reduced chi squared is also computed here

makefile: compiles main.f90, read_write.f90, nuclear_model.f90, linear_algebra.f90, types.f90

## Running the Code

To compile, type in terminal:

```$ make ```

The code will then compile and create the program 'nuclear-reactor'.

To run the program, type in terminal:
```$ ./nuclear_energies```

The program will then write the binding energies to 'results.dat' and 
number of neutrons to 'results_advanced.dat'

To view the plots, open 'plots_analysis.ipynb' and select 'Run All'.

To clear output files, type in terminal:
 
```$make clean```