!-----------------------------------------------------------------------
!Module: nuclear_model
!-----------------------------------------------------------------------
!! By: Malida Hecht
!!
!! This module contains the subroutines and functions needed to compute the
!! semi-empirical mass formula.
!!----------------------------------------------------------------------
!! Included subroutines:
!!
!! find_best_parameters     finds cvol, csurf, casym, ccoulomb, cpair and prints to terminal
!! construct_alpha_beta     creates alpha matrix and beta vector for finding c parameters
!! stability                finds the minimum binding energy per nucleon, and stores the associated
!!                          number of neutrons to an array
!! dripline                 finds the associated number of neutrons for which the separation energy 
!!                          becomes negative
!! print_best_parameters    subroutine for printing c parameters and associated uncertainties to terminal
!! calculate_linear_terms   creates an array of linear terms for semi empirical mass formula
!!----------------------------------------------------------------------
!! Included functions:
!!
!! surface_term             calculates the surface term for semi-empirical mass formula
!! asymmetry_term           calculates the asymmetry term for the semi-empirical mass formula
!! coulomb_term             calculates the coulomb terms for the semi-empirical mass formula
!! volume_term              calculates the volume terms for the semi-empirical mass formula
!! pairing_term             calculates the pairing term for the semi-empirical mass formula
!! semi_empirical_mass      calculates the semi-empirical mass formula using computed linear 
!!                          terms and parameters from alpha  matrix
!! semi_empirical_error     calculates the error from the semi-empirical mass formula
!! separation_energy        calculates the separation energy
!!----------------------------------------------------------------------
module nuclear_model
use types
use linear_algebra, only : solve_linear_system
implicit none

private

public :: find_best_parameters, semi_empirical_mass, semi_empirical_error, stability, dripline
contains


!-----------------------------------------------------------------------
!! Subroutine: find_best_parameters
!-----------------------------------------------------------------------
!! By: Malida Hecht
!!
!! This subroutine checks if c_parameters and covariance matrix are allocated.
!! If they are already allocated the subroutine deallocates them, and then allocates them
!! to length n_parameters. 
!! The subroutine then calls construct_alpha_beta and solve_linear system
!! to construct the alpha matrix and beta array and solves the linear system
!! to determine a vector that holds the parameters c_vol, c_surf, c_pair, c_asym, c_coulomb
!! from the semi-empirical mass formula. The subroutine calls the print_best_parameters
!! subroutine to print the computed semi-empirical mass parameters to the terminal.
!!----------------------------------------------------------------------
!! Input:
!!
!! n_protons        integer     Array containing the number of protons in each data point
!! n_neutrons       integer     Array containing the number of neutrons in each data point
!! exp_values       real        Array containing the binding energy in each data point
!! uncertainties    real        Array containing the statistical uncertainty in each data point
!-----------------------------------------------------------------------
!! Output:
!!
!! c_parameters     real        Array containing the semi-empirical mass formula parameters
!! covariance       real        Array containing the covariance matrix of the parameters
!-----------------------------------------------------------------------
subroutine find_best_parameters(n_protons, n_neutrons, exp_values, uncertainties, c_parameters, covariance)
    implicit none
    integer, intent(in) :: n_protons(:), n_neutrons(:)
    real(dp), intent(in) :: exp_values(:), uncertainties(:)
    real(dp), intent(out), allocatable ::  c_parameters(:), covariance(:,:)

    ! If you do the extra credit you would change this to 6
    integer, parameter :: n_parmaters = 5

    real(dp) :: alpha(1:n_parmaters,1:n_parmaters), beta(1:n_parmaters)

    ! c_parameters and covariance were passed as arguments and need to be
    ! allocated. Deallocate them if they're allocated and then allocate them
    ! with the correct size
    if (allocated(c_parameters)) then !check if allocated
        deallocate(c_parameters)
        allocate(c_parameters(1:n_parmaters))
    else
        allocate(c_parameters(1:n_parmaters))
    end if

    if (allocated(covariance)) then
        deallocate(covariance)
        allocate(covariance(1:n_parmaters,1:n_parmaters))
    else
        allocate(covariance(1:n_parmaters,1:n_parmaters))
    end if

    call construct_alpha_beta(n_protons, n_neutrons, exp_values, uncertainties, alpha, beta)

    ! The subroutine below (defined in the linear_algebra module) should solve
    ! the matrix equation in the README and return the c_parameters and the
    ! inverse of alpha (the covariance matrix)
    call solve_linear_system(alpha,beta,c_parameters,covariance)
    ! Now just print the parameters (with it's uncertainties) to screen
    call print_best_parameters(c_parameters,covariance)
end subroutine find_best_parameters

!-----------------------------------------------------------------------
!! Subroutine: construct_alpha_beta
!-----------------------------------------------------------------------
!! By: Malida Hecht
!!
!! This subroutine calls the subroutine calculate_linear_terms, and finds the 
!! linear term for each data point depending on the number of protons and neutrons
!! and calculates the ij-th component of alpha and the i-th component of beta for
!! all components of alpha and beta, and stores them as a matrix and array, respectively.
!!----------------------------------------------------------------------
!! Input:
!!
!! n_protons        integer     Array containing the number of protons in each data point
!! n_neutrons       integer     Array containing the number of neutrons in each data point
!! exp_values       real        Array containing the binding energy in each data point
!! uncertainties    real        Array containing the statistical uncertainty in each data point
!-----------------------------------------------------------------------
!! Output:
!!
!! alpha            real        Array containing the alpha matrix
!! beta             real        Array containing the beta vector
!-----------------------------------------------------------------------
subroutine construct_alpha_beta(n_protons, n_neutrons, exp_values, uncertainties, alpha, beta)
    implicit none
    integer, intent(in) :: n_protons(:), n_neutrons(:)
    real(dp), intent(in) :: exp_values(:), uncertainties(:)
    real(dp), intent(out) :: alpha(:,:), beta(:)

    integer :: n_data, n_parmaters, alpha_shape(1:2), i, j, k
    real(dp):: linear_terms(1:size(beta))

    
    
    n_data = size(uncertainties)
    alpha_shape = shape(alpha)
    n_parmaters = alpha_shape(1)

   ! print*,  n_parmaters

    ! Check if the alpha array is a square matrix
    if (alpha_shape(2) .NE. n_parmaters) then
        PRINT *, 'ERROR: alpha is not a square matrix.'
        STOP
    end if

    ! Also check that beta has the same number of elements as alpha has rows (or columns)
    if (size(beta) .NE. n_parmaters) then
        PRINT *, 'ERROR: beta does not have the same number of elements as alpha has rows'
        STOP 
    end if

    alpha = 0._dp
    beta = 0._dp

    
        ! The subroutine below should return the f_\alpha(Z_i,N_i) terms defined in
        ! the README file
        !
        ! how would you fill the alpha and beta arrays?
        !
        ! Don't hard code the fact that the model has five terms. Your routine
        ! should work independent of the number of terms in the linear model.
        ! That will allow you to easily implement the extra credit part of 
        ! the project
        
        do i = 1,n_parmaters

            do j = 1,n_parmaters

                do k = 1, n_data
                    call calculate_linear_termns(n_protons(k), n_neutrons(k), linear_terms)

                    alpha(i,j) = alpha(i,j) + (( linear_terms(i) * linear_terms(j) ) / (uncertainties(k))**2.)

                    end do
                
            end do

            do k = 1, n_data

                call calculate_linear_termns(n_protons(k), n_neutrons(k), linear_terms)

                beta(i) = beta(i) + ( ( linear_terms(i) * exp_values(k) ) / (uncertainties(k))**2. )

            end do
        end do

    print *, ''
    print *, 'alpha matrix is:'
    print *, alpha

    

end subroutine construct_alpha_beta

!-----------------------------------------------------------------------
!! Subroutine: calculate_linear_termns
!-----------------------------------------------------------------------
!! by: Malida Hecht
!!
!! This subroutine calculates the linear terms of the semi-empirical
!! mass formula for each proton (Z) and neutron (N), and stores them as 
!! a 1-d array.
!!----------------------------------------------------------------------
!! Input:
!!
!! Z                integer     number of protons in an isotope
!! N                integer     number of neutrons in an isotope
!-----------------------------------------------------------------------
!! Output:
!!
!! linear_terms        real        Array containing the linear terms in the semi-empirical mass formula
!-----------------------------------------------------------------------
subroutine calculate_linear_termns(Z, N, linear_terms)
    implicit none
    integer, intent(in) :: Z, N
    real(dp), intent(out) :: linear_terms(:)

    ! We could write down all the formulas for each term here. However, in
    ! order to keep the code readable and easy to understand  we'll  separate
    ! them into different functions
    linear_terms(1) = volume_term(Z,N)
    linear_terms(2) = surface_term(Z,N)
    linear_terms(3) = asymmetry_term(Z,N)
    linear_terms(4) = coulomb_term(Z,N)
    linear_terms(5) = pairing_term(Z,N)
    ! If you do the extra credit you would add your new term here
    ! linear_terms(6) = my_extra_term(Z,N)
end subroutine calculate_linear_termns

!-----------------------------------------------------------------------
!! function: volume_term
!-----------------------------------------------------------------------
!! By: Malida Hecht
!!
!! This function computes the volume term from the semi-emirical mass formula:
!! A = Z + N
!!----------------------------------------------------------------------
!! Input:
!!
!! Z            integer     number of protons in a nucleus
!! N            integer     number of neutrons in a nucleus
!-----------------------------------------------------------------------
!! Output:
!!
!! r            real        volume term
!-----------------------------------------------------------------------
real(dp) function volume_term(Z, N) result(r)
    implicit none
    integer, intent(in) :: Z, N
     r = Z + N
end function volume_term

!-----------------------------------------------------------------------
!! function: surface_term
!-----------------------------------------------------------------------
!! By: Malida Hecht
!!
!! This function computes the surface area term from the semi-empirical mass
!! formula:
!! A^(2/3) = (Z + N) ^ (2/3)
!!----------------------------------------------------------------------
!! Input:
!!
!! Z            integer     number of protons in a nucleus
!! N            integer     number of neutrons in a nucleus
!-----------------------------------------------------------------------
!! Output:
!!
!! r            real        surface term
!-----------------------------------------------------------------------
real(dp) function surface_term(Z, N) result(r)
    implicit none
    integer, intent(in) :: Z, N
    r = (Z + N)**(2._dp / 3._dp)
end function surface_term

!-----------------------------------------------------------------------
!! function: asymmetry_term
!-----------------------------------------------------------------------
!! By: Malida Hecht
!!
!! This function computes the asymmetric term from the semi-empirical
!! mass formula:
!! (N - Z)^2 / A ^ (1/3) = (N - Z)^2 / (N + Z) ^ (1/3)
!!----------------------------------------------------------------------
!! Input:
!!
!! Z            integer     number of protons in a nucleus
!! N            integer     number of neutrons in a nucleus
!-----------------------------------------------------------------------
!! Output:
!!
!! r            real        asymmetry term
!-----------------------------------------------------------------------
real(dp) function asymmetry_term(Z, N) result(r)
    implicit none
    integer, intent(in) :: Z, N
    integer :: A
    A = Z + N
    r = (N - Z)**2._dp / (A) 
end function asymmetry_term

!-----------------------------------------------------------------------
!! function: coulomb_term
!-----------------------------------------------------------------------
!! By: Malida Hecht
!!
!! This function computes the coulomb term from the semi-empirical mass
!! formula Z(Z-1)/A^(1/3) + Z(Z-1)/(Z+N)^(1/3)
!!----------------------------------------------------------------------
!! Input:
!!
!! Z            integer     number of protons in a nucleus
!! N            integer     number of neutrons in a nucleus
!-----------------------------------------------------------------------
!! Output:
!!
!! r            real        coulomb term
!-----------------------------------------------------------------------
real(dp) function coulomb_term(Z, N) result(r)
    implicit none
    integer, intent(in) :: Z, N
    r = Z * (Z- 1) / (Z + N)**(1._dp/3._dp)
end function coulomb_term

!-----------------------------------------------------------------------
!! function: pairing_term
!-----------------------------------------------------------------------
!! By: Malida Hecht
!!
!! This function computes the pairing term from the semi-empirical
!! mass formula, and determines the delta value, depending on if N and Z are
!! both even or both odd, or not both odd/even.
!!----------------------------------------------------------------------
!! Input:
!!
!! Z            integer     number of protons in a nucleus
!! N            integer     number of neutrons in a nucleus
!-----------------------------------------------------------------------
!! Output:
!!
!! r            real        pairing term
!-----------------------------------------------------------------------
real(dp) function pairing_term(Z, N) result(r)
    implicit none
    integer, intent(in) :: Z, N
    integer :: Delta_Coulomb

    ! you might wanna define another function for the \delta(Z,N) factor in
    ! this term

    if ( MOD(Z,2) == 0 .AND. MOD(N,2) == 0 ) then
        Delta_Coulomb = 1
    else if ( MOD(Z,2) == 1 .AND. MOD(N,2) == 1 ) then
        Delta_Coulomb = -1
    else  ! A odd (either Z or N is odd, not both)
        Delta_Coulomb = 0
    endif
    
    r = (Z + N)**(-3._dp/4._dp) * Delta_Coulomb
    
end function pairing_term

!-----------------------------------------------------------------------
!! Subroutine: print_best_parameters
!-----------------------------------------------------------------------
!! By: Malida Hecht
!!
!! This subroutine prints the calculated parameters for the semi-empirical
!! mass formula to the terminal, and provides the associated uncertainty.
!!----------------------------------------------------------------------
!! Input:
!!
!! c_parameters     real        Array containing the best fit parameters
!! covariance       real        Array containing covariance matrix
!-----------------------------------------------------------------------
subroutine print_best_parameters(c_parameters, covariance)
    implicit none
    real(dp), intent(in) :: c_parameters(:), covariance(:,:)

    ! This is an example of how to define and use formats

    ! How can you use the error formula in the README to calculate the error
    ! bar in each parameter?
    
    !print *,
    
    print *, 'Best fit values:              value                 uncertainty'
    print 1, ' Volume parameter:   ', c_parameters(1) , sqrt(covariance(1,1))
    print 1, ' Surface parameter:  ', c_parameters(2) , sqrt(covariance(2,2))
    print 1, ' Asymmetry parameter:', c_parameters(3) , sqrt(covariance(3,3))
    print 1, ' Coulomb parameter:  ', c_parameters(4) , sqrt(covariance(4,4))
    print 1, ' Pairing term:       ', c_parameters(5) , sqrt(covariance(5,5))

1 format(a,f15.8,e28.16)
end subroutine print_best_parameters



!-----------------------------------------------------------------------
!! function: semi_empirical_mass
!-----------------------------------------------------------------------
!! By: Malida Hecht
!!
!! This function computes the binding energy using the semi-empirical mass
!! formula.
!! BE = cvol A + csurf A^2/3 + casym (N-Z)^2/A + ccoul Z(Z-1)/A^1/3 + cpair A^-3/4* delta 
!!----------------------------------------------------------------------
!! Input:
!!
!! c    real        Array containing the parameters of the semi-empirical mass formula
!! Z    integer     number of protons in an isotope
!! N    integer     number of neutrons in an isotope
!-----------------------------------------------------------------------
!! Output:
!!
!! r    real        Binding energy
!-----------------------------------------------------------------------
real(dp) function semi_empirical_mass(c, Z, N) result(r)
    implicit none
    real(dp), intent(in) :: c(:)
    integer, intent(in) :: Z, N
    integer :: n_terms, i 
    real(dp) :: linear_terms(1:size(c))

    ! You can call the calculate_linear_termns subroutine and use its output
    ! to calculate the binding energy
    call calculate_linear_termns(Z, N, linear_terms)
    
    ! Determine size of linear terms for do loop
    n_terms = size(linear_terms)

    ! Initialize BE 
     r = 0._dp

    ! Compute Semi-Empirical Mass Formula
    do i = 1, n_terms
        r = r + c(i) * linear_terms(i)
    end do

    
end function semi_empirical_mass

!-----------------------------------------------------------------------
!! function: semi_empirical_error
!-----------------------------------------------------------------------
!! By: Malida Hecht
!!
!! This function computes the propagated uncertainty from the semi-empirical
!! mass formula.
!! (delta g)^2 = SUM( dg/x_i * dg/dx_j *C_ij )
!!----------------------------------------------------------------------
!! Input:
!!
!! covariance   real        2D array containing the parameters' covariance matrix
!! Z            integer     number of protons in an isotope
!! N            integer     number of neutrons in an isotope
!-----------------------------------------------------------------------
!! Output:
!!
!! r            real        statistical uncertainty in the binding energy
!-----------------------------------------------------------------------
real(dp) function semi_empirical_error(covariance, Z, N) result(r)
    implicit none
    real(dp), intent(in) :: covariance(:,:)
    integer, intent(in) :: Z, N
    integer :: i, j, n_terms , size_terms
    real(dp), allocatable:: linear_terms(:)


    size_terms = SQRT(FLOAT(size(covariance)))


    if (allocated(linear_terms)) then !check if allocated
        deallocate(linear_terms)
        allocate(linear_terms(1:size_terms))
    else
        allocate(linear_terms(1:size_terms))
    end if

   
    
    ! Do you need new functions or subroutine to calculate the derivatives of
    ! the semi-empirical mass formula with respect of each of the c
    ! coefficients or is it already coded?
    call calculate_linear_termns(Z, N, linear_terms)
    ! Follow the error formula in the README to calculate the theoretical
    ! error in the binding energy. The formula in the README gives the square
    ! of the error, don't forget to take the square root



    n_terms = size(linear_terms)

    ! initialize error

    r = 0._dp
    
    do i = 1, n_terms

        do j = 1, n_terms

            r = r + (linear_terms(i)* linear_terms(j) * covariance(i,j))

        end do
    
    end do

end function semi_empirical_error

!--------------------------------------------------------------------------------
! Your advanced subroutines go here.
! Remember to document them!

! If you need any auxiliary functions (e.g. to look for the most bound nuclei
! given a value for Z or to calculate the separation energy) you can also
! define them here.

! Remember that the most bound nuclei is the one with the lowest (i.e. largest
! negative number) binding energy *per number of nucleons*.

!--------------------------------------------------------------------------------
! subroutine: stability
!--------------------------------------------------------------------------------
! By: MALIDA HECHT
! 
! This subroutine searches for the lowest binding energy per nucleon
! for each Z from Z = 1 to Z = 118.
! The number of neutrons from the associated isotope is stored to an array.
! 
!--------------------------------------------------------------------------------
! input:
!
! n_protons         array containing the number of protons for each data point
! n_neutrons        array containing the number of neutrons for each data point
! c                 array containing the parameters for the semi-empirical mass formula
!
!--------------------------------------------------------------------------------
!Output:
!
! n_stable          array containing the number of neutrons associated with the lowest binding
!                   energy per nucleon for each associated number of protons
! p_stable          array for number of protons from Z = 1-118
!
!--------------------------------------------------------------------------------
subroutine stability(n_protons, n_neutrons, c, n_stable,p_stable)

    implicit none
    integer, intent(in) :: n_protons(:), n_neutrons(:)
    real(dp), intent(in) :: c(:)
    integer, intent(out) :: n_stable(1:118),p_stable(1:118)
    real(dp) :: BE(1:size(n_protons)), per_nuc(1:size(n_protons))
    integer :: n, z, i, indx

    n = size(n_protons)

    do z = 1, 118 ! goes through Z from 1-118

        ! initialize dummy arrays
        BE = 0._dp
        per_nuc = 0._dp


        do i = 1, n ! constructs an array of length n_protons

            if (z == n_protons(i)) then ! if ith element in the array is equal to Z, compute BE

                BE(i) = semi_empirical_mass(c,n_protons(i),n_neutrons(i)) ! constructs an array of binding energies
                per_nuc(i) = BE(i) / (n_protons(i) + n_neutrons(i)) ! array of binding energy per nucleon

           ! else ! if ith element is not equal to Z, then fill an array w/ zeroes

               ! BE(i) = 0._dp
               ! per_nuc(i) = 0._dp
           
            end if

        
        end do

        indx = minloc(per_nuc, DIM = 1) ! locates minima in array per_nuc

        n_stable(z) = n_neutrons(indx) 
        p_stable(z) = z 
        !print*, p_stable(z) ,n_stable(z)

    end do

end subroutine stability


!--------------------------------------------------------------------------------
!subroutine: dripline
!--------------------------------------------------------------------------------
! By: Malida Hecht
!
! This subroutine finds the neutron dripline for Z = 1 to 118
! The subroutine calculates the separation energy for each N and Z, and stores the 
! associated number of neutrons for the position when the separation energy is no longer
! positive.
!--------------------------------------------------------------------------------
! Input:
! c     array containing parameters for semi-empirical mass formula
! 
!--------------------------------------------------------------------------------
! Output:
!--------------------------------------------------------------------------------
subroutine dripline( n_drip,c)

    implicit none
    !integer, intent(in) :: n_protons(:), n_neutrons(:)
    real(dp), intent(in) :: c(:)
    integer, intent(out) :: n_drip(1:118)!,p_drip(1:118)
    real(dp) :: SE!, n_array(1:size(n_protons))
    
    integer :: n, z, i, indx

    

    do z = 1, 118

        SE = 1.

        n = 1

        do

            SE  = separation_energy(c,z,n)

            if (SE .LE. 0.) exit

            n = n + 1
        end do 

        n_drip(z) = n

        !print*, z, n_drip(z)

    end do

end subroutine dripline

!--------------------------------------------------------------------------------
! function: separation_energy
!--------------------------------------------------------------------------------
! By: Malida Hecht
!
! This function computes the netron separation energy
! S_n = BE(Z,N-1) - BE(Z,N)
!--------------------------------------------------------------------------------
! Input:
! c     parameters for semi-empirical mass formula
! Z     number of protons
! N     number of neutrons
!--------------------------------------------------------------------------------
! Output:
! s     separation energy
!--------------------------------------------------------------------------------

real(dp) function separation_energy(c,Z,N) result(s)
implicit none
    real(dp), intent(in) :: c(:)
    integer, intent(in) :: Z, N


    s = semi_empirical_mass(c, Z, N-1) -  semi_empirical_mass(c, Z, N)

end function separation_energy




end module nuclear_model