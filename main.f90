! Program: nuclear_energies
! By:  Malida Hecht
!-----------------------------------------------------------------------------
! This program takes data from a data file and uses the data to determine the 
! best fit parameters for the semi-empirical mass formula. The program then uses
! these parameters to compute the binding energies for each data point with the 
! semi-empirical mass formula and the best fit parameters. 
! The best fit parameters are printed to terminal.
! The theoretical binding energies are then written into a results.dat file. 
!
! The program then finds the neutron stability line for Z = 1 to 118, by finding the 
! minimum binding energy per nucleon and the maximum number of neutrons for which
! the separation energy is positive for the neutron dripline. The respective neutron
! values for each Z are written to a results_advanced.dat file.
!-----------------------------------------------------------------------------
program nuclear_energies
use types
use read_write, only : read_exp_data, write_predictions, write_predictions_adv!, ... your advanced subroutines would go here
use nuclear_model, only : find_best_parameters, stability, dripline!, ... your advanced subroutines would go here
implicit none

integer, allocatable :: n_protons(:), n_neutrons(:)
real(dp), allocatable :: exp_values(:), uncertainties(:), c_parameters(:), covariance(:,:)
integer :: n_stable(1:118), p_stable(1:118), n_drip(1:118)

call read_exp_data(n_protons, n_neutrons, exp_values, uncertainties)
call find_best_parameters(n_protons, n_neutrons, exp_values, uncertainties, c_parameters, covariance)
call write_predictions(exp_values, uncertainties, c_parameters, covariance, n_protons, n_neutrons)


!------------------------------------------------------------
!ADVANCED PART OF THE PROJECT

! In the nuclear_model module write two new subroutines and call them here.
! One to find the position of the stable isotopes
! One to find the position of the neutron dripline
! 
call stability(n_protons, n_neutrons, c_parameters, n_stable, p_stable)
call dripline( n_drip,c_parameters)

! In the read_write module write a new subroutine to write the position of the
! stable isotopes and neutron dripline

call write_predictions_adv(c_parameters, n_protons, n_neutrons,n_stable, p_stable, n_drip)


end program nuclear_energies