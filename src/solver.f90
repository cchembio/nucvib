subroutine setup_solver()

  use mod_vibctrl

  implicit none

  select case(imethod)
    case(1) ! FBR
      call setup_fbr(nD,mass,iprt,efakt)
    case(2) ! Sinc-DVR
      call setup_dvr(nD,imethod,ipot,efakt,iprt)
    case(3) ! Fourier-Grid Hamiltonian
      call setup_fgh(nD,imethod,ipot,iprt)
  end select

end subroutine

subroutine setup_fbr(nD,mass,iprt,efakt)

  use mod_tools, only: timer
  use mod_vibctrl, only: ipot,its,conv,lisotrop,iconst
  use mod_pot_dat
  use mod_harm_dat
  use mod_fbr_dat
  use mod_constrained
  use mod_trust_region

  implicit none

  integer,          intent(in) :: nD
  double precision, intent(in) :: mass
  integer,          intent(in) :: iprt
  double precision, intent(in) :: efakt

  call harmonic(nD,mass,iprt,efakt)
  call timer('Harmonic',+1)
  if(ipot.eq.1)  call convert_trust_region_x2q(nD,mass,ylam,qco)
  if(iconst.eq.1) call convert_constraint(nD,mass,ylam,qco)
  call read_fbr_basis_parameters(nD,maxpot) 
  if(its.ne.0) then
    call timer('Autobasis',-1)
    call autobasis(nD,nc,cv,pot,maxpot,om,ylam, &
                   qco,its,conv,efakt,iprt)
    call timer('Autobasis',+1)
  endif
  if(lisotrop) call isotropic_basis(nD,mass,om,ylam,qco)
  call build_fbr_basis(nD)
  call print_fbr_basis(nD,iprt,efakt)
  call make_gauss(nD,nfu,mpu,0)
  return

end subroutine

subroutine setup_dvr(nD,imethod,ipot,efakt,iprt)

  use mod_tools, only: timer
  use mod_vibctrl, only: its,conv

  implicit none

  integer,          intent(in) :: nD
  integer,          intent(in) :: imethod
  integer,          intent(in) :: ipot
  double precision, intent(in) :: efakt
  integer,          intent(in) :: iprt

  call timer('Setup',+1)
  if(ipot.eq.1.or.ipot.eq.4) then
    call setup_grid_poly(nD)
    call timer('Autogrid',-1)
    call autogrid(nD,its,conv,efakt,iprt)
    call timer('Autogrid',+1)
  endif
  call print_grid(nD,imethod,iprt)
  return

end subroutine

subroutine setup_fgh(nD,imethod,ipot,iprt)

  implicit none

  integer, intent(in) :: nD
  integer, intent(in) :: imethod
  integer, intent(in) :: ipot
  integer, intent(in) :: iprt

  if(ipot.ne.1) call setup_grid_poly(nD)
  call print_grid(nD,imethod,iprt)
  return

end subroutine

