subroutine init_hamiltonian(N,iopt,iprt)

  use mod_memory
  use mod_ham_dat

  implicit none 

  integer, intent(in) :: N
  integer, intent(in) :: iopt
  integer, intent(in) :: iprt

  call malloc(Hmat,N,N,"Hmat")
  Hmat=0.d0
! if(iopt.ge.2) then  
!   call malloc(Tmat,N,N,'Tmat')
!   Tmat=0.d0
!   call malloc(Vmat,N,N,'Vmat')
!   Vmat=0.d0
! endif
  if(iprt.ge.1) call mem_report('HAMILTONIAN')
  return

end subroutine

subroutine reset_hamiltonian()

  use mod_ham_dat

  implicit none 

  deallocate(Hmat)
  if(allocated(Tmat)) deallocate(Tmat)
  if(allocated(Vmat)) deallocate(Vmat)
  return

end subroutine

subroutine build_hamiltonian()

  use mod_vibctrl

  implicit none

  write(6,'(/1x,"========================")')
  write(6,'( 1x,"BUILDING ",A3,"-HAMILTONIAN")') cmeth(imethod)
  write(6,'( 1x,"========================")')
  select case(imethod)
    case(1)
      call build_fbr_hamiltonian(nD,iprt,efakt)
    case(2)
      call build_dvr_hamiltonian(nD,xmass,ipot,iprt,efakt)
    case(3)
      call build_fgh_hamiltonian(nD,iprt,efakt)
  end select
  return

end subroutine

subroutine build_fbr_hamiltonian(nD,iprt,efakt)

  use mod_vibctrl, only: ipot,ipatch
  use mod_tools, only: timer
  use mod_harm_dat
  use mod_fbr_dat
  use mod_trust_region

  implicit none
  
  integer, intent(in) :: nD
  integer, intent(in) :: iprt
  double precision, intent(in) :: efakt

  call timer('Hamiltonian',-1)
  call init_hamiltonian(nbas,iprt,iprt)
  if(ipatch.eq.1.and.ipot.eq.1) call report_trust_region(nD)
  call fbr_gauss_Hmat_nD(nD,om,ylam,qco,mpu,HOn,XQn,XJn, &
                         nbas,bas,iprt)
  call check_sparsity(nbas)
  call print_hamiltonian(nbas,iprt,efakt)
  call timer('Hamiltonian',+1)
  return

end subroutine

subroutine build_dvr_hamiltonian(nD,mass,ipot,iprt,efakt)

  use mod_tools, only: timer
  use mod_grid_dat
  use mod_ham_dat

  implicit none

  integer,          intent(in) :: nD
  double precision, intent(in) :: mass
  integer,          intent(in) :: ipot
  integer,          intent(in) :: iprt
  double precision, intent(in) :: efakt

  call timer('Hamiltonian',-1)
  call init_hamiltonian(ng,2,iprt)
  call build_Tkin_nD_sincDVR(nD,ngi,ng,dx,mass)
  call build_Vpot_nD_DVR(nD,ngi,ng,xmin,dx,xscale,ipot)
! Hmat = Tmat + Vmat
  call check_sparsity(ng)
  call print_hamiltonian(ng,iprt,efakt)
  call timer('Hamiltonian',+1)
  return

end subroutine

subroutine build_fgh_hamiltonian(nD,iprt,efakt)

  use mod_grid_dat

  implicit none

  integer,          intent(in) :: nD
  integer,          intent(in) :: iprt
  double precision, intent(in) :: efakt

  call init_hamiltonian(ng,2,iprt)
  return

end subroutine

subroutine print_hamiltonian(n,iprt,efakt)

  use mod_tools,      only: matrix_print
  use mod_ham_dat

  implicit none

  integer, parameter :: nmax=20

  integer,          intent(in) :: n
  integer,          intent(in) :: iprt
  double precision, intent(in) :: efakt

  if(iprt.le.1) return
! if(iprt.gt.2) then
!   write(6,'(/1x,"KINETIC ENERGY MATRIX")')
!   call matrix_print(n,min(nmax,n),Tmat,efakt)
!   write(6,'(/1x,"POTENTIAL ENERGY MATRIX")')
!   call matrix_print(n,min(nmax,n),Vmat,efakt)
! endif
  write(6,'(/1x,"HAMILTONIAN MATRIX")')
  call matrix_print(n,min(nmax,n),Hmat,efakt)
  return

end subroutine

subroutine diagonalize_hamiltonian()

  use mod_vibctrl
  use mod_tools, only: timer
  use mod_ham_dat
  use mod_eig_dat
  use mod_constrained

  implicit none

  write(6,'(/1x,"=========================")') 
  write(6,'( 1x,"DIAGONALIZING HAMILTONIAN")') 
  write(6,'( 1x,"=========================")') 
  call timer('Diagonalize',-1)
  call init_eigval(size(Hmat,1),neig,iprt)
  call diagonalize(size(Hmat,1),Hmat,neig,ev,xk,idiag)
  call timer('Diagonalize',+1)
  if(iconst.eq.1) then
    write(6,'(/1x,"--------------------------------")') 
    write(6,'( 1x,"Starting constrained calculation")') 
    write(6,'( 1x,"--------------------------------")') 
    write(6,'(/1x,"Unconstrained Eigenvalue:",F20.10)') ev(1)*efakt 
    call timer('Constrained',-1)
    call constrained_opt(nD,f)
    call add_constraint(nD,f,Hmat)
    call diagonalize(size(Hmat,1),Hmat,neig,ev,xk,idiag)
    call timer('Constrained',+1)
  endif
  return

end subroutine

subroutine check_sparsity(n)

  use mod_conversion, only: facte
  use mod_ham_dat, only: Hmat

  implicit none

  double precision, parameter :: thr_sparse=1.d-4

  integer, intent(in) :: n

  integer :: i,j,icnt
  double precision :: val

  icnt=0
  do i=1,n
    do j=i,n
      val=Hmat(j,i)*facte
      if(abs(val).gt.thr_sparse) icnt=icnt+1
    enddo
  enddo
  write(6,'(/1x,"SPARSITY ANALYSIS")')
  write(6,'(/1x,"    FULL:",I15)') n*n
  write(6,'( 1x,"    UPLO:",I15)') n*(n+1)/2
  write(6,'( 1x,"    KEEP:",I15)') icnt
  write(6,'( 1x,"   RATIO:",F15.2)') dble(icnt)/dble(n*n)*100.d0
  return

end subroutine

