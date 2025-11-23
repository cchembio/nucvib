program NucVib
 
  use mod_tools, only: timer
  use mod_memory
  use mod_parallel
  use mod_conversion, only: init_conversion
 
  implicit none

  call timer('Harmonic',-1)
  call init_conversion()
  call get_env_parallel()
  call reset_mem()
  ! first we read all the relevant "basic" program parameters
  ! which define: - how many dimensions are we treating?
  !               - what particle are we handling i.e. the mass?
  !               - what type of potential are we dealing with?
  !               - how do we want to solve the Schrödinger equation?
  !               - set some printing parameters (units & print level)
  !
  call get_progpars()
  !
  ! Now we obtain the potential energy function. This can be given/handled
  ! in different ways, defined by the IPOT variable:
  ! 
  ! - Polynomial representations
  !     an already fitted analytic representation is provided
  ! - Grid based representations
  !   when using one of the grid based solvers (DVR/FGH) the potential
  !   can be provided directly on the grid which is used in the solver.
  !    c) Here the potential is provided in a "list" based fashion:
  !       CO1 CO2 CO3 ... COn E(CO1,CO2,CO3,...,COn)
  !    d) Here the potential is provided in a "cube" style fashion:
  !
  call setup_potential()
  !
  ! With this information we can set up the solver defined by IMETHOD.
  ! Available solvers are: 
  !    1) A finite basis set representation (FBR) using harmonic oscillator
  !       functions. This requires an analytic representation of the potential.
  !    2) A Sinc-discrete variable representation (DVR) solver, which works with
  !       both an analytic representation of the potential as well as a user provided grid.
  !       In the former case the DVR grid can be defined by the user
  !    3) A Fourier-grid Hamiltonian (FGH) solver. This works similar to the DVR above
  !       but has a slightly different form for kinetic energy 
  ! Depending on the IPOT and IMETHOD combination we might need to read some parameters that 
  ! define the basis (FBR) or the grid (DVR/FGH with IPOT=1,2)
  !
  call setup_solver()
  ! 
  ! In case a density analysis is requested (NDENS =/= 0) the grid, on which the density
  ! evaluated, is constructed here. For the grid based methods (DRV & FGH) this is already done.
  ! Then, only basic information about the molecular system (i.e. geometry) is read, in order
  ! to print a proper cube file. For FBR we also setup the Operators needed for
  ! the expectation values.
  !
  call setup_density()
  ! 
  ! Here we build the hamiltonian depending on the IPOT and IMETHOD combination.
  ! 
  call build_hamiltonian()
  ! 
  ! Next we diagonalize the Hamiltonian. Depending on IDIAG different diagonalizers are used.
  !   1) Standard LAPACK dense diagonalizer for ALL  eigenvalues (DSYEV) 
  !   2) Standard LAPACK dense diagonalizer for ALL  eigenvalues (DSYEVD)
  !   3) Standard LAPACK dense diagonalizer for NEIG eigenvalues (DSYEVR)
  !   4) Standard LAPACK dense diagonalizer for NEIG eigenvalues (DSYEVX)
  !
  call diagonalize_hamiltonian()
  ! 
  ! Final printout of the program. Will include density evaluation if requested.
  !
  call timer('Results',-1)
  call print_results()
  call timer('Results',+1)
  !
  ! Were done so let's shut down the program "gracefully"
  !
  call nvibterminate(0)

end program
