!-----------------------------------------------------------------------
!Module: read_write
!-----------------------------------------------------------------------
!! By: Malida Hecht
!!
!! This module reads the output from a data file provided by user
!! and stores the necessary data (after verifying it exists)
!! to four arrays: n_protons, n_neutrons, uncertainties, and exp_values.
!!
!! The results for computing theoretical binding energies using the 
!! semi empirical mass formula and its associated error to results.dat
!!
!! The results for neutron stability and the dripline are written to
!! results_advanced.dat
!!----------------------------------------------------------------------
!! Included subroutines:
!!
!! read_exp_data            asks user to provide a data filename, reads data file
!!                          and stores data to arrays
!!
!! write_predictions        writes binding energies from semiempirical mass formula
!!                          and associated error to results.dat file
!!
!! write_predictions_adv    writes neutron values for neutron stability based on 
!!                          minimum binding energy per nucleon and neutron values
!!                          of neutron dripline to results_advanced.dat
!!
!!----------------------------------------------------------------------
module read_write

use types
use nuclear_model, only : semi_empirical_mass, semi_empirical_error, stability, dripline

implicit none

private
public :: read_exp_data, write_predictions, write_predictions_adv

contains

!-----------------------------------------------------------------------
!! Subroutine: read_exp_data
!-----------------------------------------------------------------------
!! By: Malida Hecht
!!
!! This subroutine asks the user to provide a data file name.
!! The file is then read and an array is created for each of the following:
!! the number of protons for each data point, the number of neutrons for
!! each data point, the binding energy of each data point and the uncertainty.
!! If the file is not found, the user is given an error statement and the program
!! ends.
!!----------------------------------------------------------------------
!! Output:
!!
!! n_protons        integer     Array containing the number of protons in each data point
!! n_neutrons       integer     Array containing the number of neutrons in each data point
!! exp_values       real        Array containing the binding energy in each data point
!! uncertainties    real        Array containing the statistical uncertainty in each data point
!-----------------------------------------------------------------------
subroutine read_exp_data(n_protons, n_neutrons, exp_values, uncertainties)
    implicit none
    integer, intent(out), allocatable :: n_protons(:), n_neutrons(:)
    real(dp), intent(out), allocatable :: exp_values(:), uncertainties(:)
    integer :: array_size, i
    real(dp) :: a, EA
    character :: num, nuc


    character(len=128) :: filename
    logical :: file_exists
    integer :: file_unit


    ! use the print statement to display a message explaining what the program
    ! does

    print *, 'This program will '

    print *, 'please provide the file name with the experimental data' 
    !reads user input and stores as filename
    read(*, '(a)') filename

    ! when trying to open a file provided by the user it's good practice to
    ! check if the file exists in the current directory
    inquire(file=trim(filename), exist=file_exists)

    if (file_exists) then
        ! Open the file and read the data. (don't forget to close the file)

        print*, 'File has been located.'

        OPEN (unit = 11, file = filename)
        ! You'll need to:
        !  * read the number of data from the first line in the file
        do i = 1, 1
            READ (11,*) array_size
        end do

        !  * skip the two following lines (there's no data in those!)
        ! this will read the next to lines and save the values as 'skip' 
        do i = 1, 2
            READ (11,*) 
        end do

       !  * allocate the arrays with the appropriate size
        ALLOCATE(n_protons(1:array_size))
        ALLOCATE(n_neutrons(1:array_size))
        ALLOCATE(exp_values(1:array_size))
        ALLOCATE(uncertainties(1:array_size))

        !  * read the data and store it in the arrays you just allocated

        ! There's additional kind of data in the file, make sure you only read
        ! the data you need. You need the columns labeled as N, Z, E and dE
        do i = 1, array_size
            READ (11,*) num, nuc, a, n_neutrons(i), n_protons(i), exp_values(i), EA, uncertainties(i)
        end do

        CLOSE(11)

        print*, 'The number of data values is: ', array_size

        print*, 'The data has been stored to the proper arrays'
     
    else
        ! Give a message saying that the file can not be found and stop the
        ! program
        print *, "The file you are looking for does not exist in this directory."
        stop
    endif
end subroutine read_exp_data

!-----------------------------------------------------------------------
!! Subroutine: write_predictions
!-----------------------------------------------------------------------
!! By: Malida Hecht
!!
!! This subroutine computes the theoretical binding energy and its associated
!! error. The suroutine then writes to a file the number of protons, the number
!! of neutrons, the experimental binding energy, the associated error, theoretical
!! binding energy from the semi-empirical mass formula, and the associated error.
!!----------------------------------------------------------------------
!! Input:
!!
!! exp_values       real        Array containing the binding energy in each data point
!! uncertainties    real        Array containing the statistical uncertainty in each data point
!! c_parameters     real        Array containing the parameters of the semi-empirical mass formula
!! covariance       real        Array containing the elements of the covariance matrix
!! n_protons        integer     Array containing the number of protons in each data point
!! n_neutrons       integer     Array containing the number of neutrons in each data point
!-----------------------------------------------------------------------
subroutine write_predictions(exp_values, uncertainties, c_parameters, covariance, n_protons, n_neutrons)
    implicit none
    real(dp), intent(in) :: exp_values(:), uncertainties(:), c_parameters(:), covariance(:,:)
    integer, intent(in) :: n_protons(:), n_neutrons(:)
    character(len=*), parameter :: file_name = 'results.dat'
    real(dp) :: binding_energy, binding_error

    integer :: i , j, n


    n = size(n_protons)
    ! Using the semi_empirical_mass and semi_empirical_error functions defined
    ! in the nuclear_model module, write a subroutine that writes down in a
    ! file the six following columns number of protons, number of neutrons,
    ! experimental binding energy, experimental error, theoretical binding
    ! energy and theoretical error

    ! Don't forget to put a header in the file.

    open(12,file=file_name)
    write(12,*) 'Protons', 'Neutrons', 'Exp. B.E.', 'Exp. Err.', 'Theory B.E.', 'Theory Err.'
    
    do i = 1, n

        binding_energy =  semi_empirical_mass(c_parameters, n_protons(i), n_neutrons(i))
        !print*, covariance

        binding_error = sqrt(semi_empirical_error(covariance, n_protons(i), n_neutrons(i)))

        write(12,*) n_protons(i) , n_neutrons(i), exp_values(i), uncertainties(i) , binding_energy, binding_error
    end do

    close(12)

    print *, ''
    print *, 'The results are printed in: ', file_name
end subroutine write_predictions

!--------------------------------------------------------------------------------
! Your advanced subroutine goes here.
! Remember to document your new subroutine

! In order to work with the jupyter notebook. Write down the results in a file named 
! 'results_advanced.dat'.
!
! The file should have 3 columns. The number of protons, the position (value
! of N) for the stable isotopes, and the position (value of N) for the neutron
! drip-line
!
! Don't forget to put a header in the file.


!-----------------------------------------------------------------------
!! Subroutine: write_predictions_adv
!-----------------------------------------------------------------------
!! By: Malida Hecht
!!
!! This subroutine writes to results_advanced.dat, the output from stability
!! and dripline subroutines called in main.f90. In column 1, the number of protons
!! ranging from 1 to 118 are written.
!! In column 2, the number of neutrons for the lowest binding energy per nucleon
!! for each Z is written.
!! In column 3, the number of neutrons for the neutron dripline are written.
!!----------------------------------------------------------------------
!! Input:
!!
!! exp_values       real        Array containing the binding energy in each data point
!! uncertainties    real        Array containing the statistical uncertainty in each data point
!! c_parameters     real        Array containing the parameters of the semi-empirical mass formula
!! covariance       real        Array containing the elements of the covariance matrix
!! n_protons        integer     Array containing the number of protons in each data point
!! n_neutrons       integer     Array containing the number of neutrons in each data point
!-----------------------------------------------------------------------

subroutine write_predictions_adv(c_parameters, n_protons, n_neutrons,n_stable, p_stable, n_drip)
    implicit none
    real(dp), intent(in) ::  c_parameters(:)
    integer, intent(in) :: n_protons(:), n_neutrons(:), n_stable(:), p_stable(:), n_drip(:)
    character(len=*), parameter :: file_name = 'results_advanced.dat'
    !integer :: n_stable(1:118), p_stable(1:118), n_drip(1:118)
    integer :: i

    !call stability(n_protons, n_neutrons, c_parameters, n_stable, p_stable)
    !call dripline(n_protons,n_neutrons, n_drip,c_parameters)


    open(13, file= file_name)
    write(13,*) 'Protons', 'N Stable', 'N Drip'

    do i = 1, 118
        write(13,*) p_stable(i), n_stable(i), n_drip(i)

        !print*, p_stable(i), n_stable(i), n_drip(i)

    end do



    close(13)
    print *, ''
    print *, 'The stability data is written in: ', file_name
end subroutine write_predictions_adv
    
end module read_write