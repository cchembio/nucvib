subroutine harmonic(nD,mass,iprt,efakt)

  use mod_tools, only: phase_convention
  use mod_vibctrl, only: ipot
  use mod_pot_dat
  use mod_harm_dat

  implicit none

  integer,          intent(in) :: nD
  integer,          intent(in) :: iprt
  double precision, intent(in) :: mass
  double precision, intent(in) :: efakt

  double precision, allocatable, dimension(:,:)   :: hess

  call init_harmonic(nD)
  allocate(hess(nD,nD))
  if(ipot.eq.1) then
    call extract_hessian(nD,nc,cv,pot,hess)
  else
    call build_hessian(nD,hess)
  endif
  if(iprt.ge.1) call print_hessian(nD,hess,1)
  call weigh_matrix(nD,hess,mass,-1.d0)
  if(iprt.ge.2) call print_hessian(nD,hess,2)
  call diagonalize(nD,hess,nD,ylam,qco,1)
  deallocate(hess)
  call phase_convention(nD,nD,qco)
  call frequencies(nD,om,ylam,qco,efakt)
! if(any(om.lt.0.d0)) call get_Eref(
  call weigh_matrix(nD,qco,mass,-0.5d0)
  return

end subroutine

subroutine init_harmonic(nD)

  use mod_harm_dat

  implicit none

  integer, intent(in) :: nD

  write(6,'(/1x,"=========")') 
  write(6,'( 1x,"HARMONICS")') 
  write(6,'( 1x,"=========")') 
  allocate(qco(nD,nD))
  qco=0.d0
  allocate(ylam(nD))
  ylam=0.d0
  allocate(om(nD))
  om=0.d0
  return

end subroutine

subroutine extract_hessian(nD,nc,cv,pot,hess)

  implicit none

  integer,          intent(in)  :: nD
  integer,          intent(in)  :: nc
  double precision, intent(in)  :: cv(nc)
  integer,          intent(in)  :: pot(nD,nc)
  double precision, intent(out) :: hess(nD,nD)

  integer :: ic,iD
  integer :: iiD,jjD
  integer :: isum

  ! Build the Hessian matrix
  do ic=1,nc
    iiD=0
    jjD=0
    isum=0
    do iD=1,nD
      isum=isum+pot(iD,ic)
      if(pot(iD,ic).le.2.and.pot(iD,ic).gt.0) then
        if(iiD.eq.0) then
          iiD=iD
        else
          jjD=iD
        endif 
      endif
    enddo
    if(isum.ne.2) cycle
    if(jjD.eq.0) then ! diagonal term
      hess(iiD,iiD)=2.d0*cv(ic)
    else
      hess(iiD,jjD)=cv(ic)
      hess(jjD,iiD)=hess(iiD,jjD)
    endif
  enddo
  return

end subroutine

subroutine build_hessian(nD,hess)

  use mod_vibctrl, only: mass

  implicit none

  double precision, parameter :: dx=0.001d0

  integer,          intent(in)  :: nD
  double precision, intent(out) :: hess(nD,nD)

  integer :: iD,jD
  integer :: istep,jstep

  double precision :: val,fi,V
  double precision :: xyz(nD)
  double precision, dimension(3) :: dgfac=(/ 1.d0,-2.d0,1.d0/)
  double precision, dimension(3) :: odfac=(/-1.d0, 0.d0,1.d0/)

  ! Build the Hessian matrix
  do iD=1,nD
    do jD=1,nD
      xyz=0.d0
      if(iD.eq.jD) then
        val=0.d0
        xyz(iD)=-2.d0*dx
        do istep=1,3
          xyz(iD)=xyz(iD)+dx
          call potproc(nD,xyz,V)
          val=val+dgfac(istep)*V
        enddo
        hess(iD,jD)=val/(dx*dx)
      else
        val=0.d0
        xyz(iD)=-2.d0*dx
        do istep=1,3
          xyz(iD)=xyz(iD)+dx
          xyz(jD)=-2.d0*dx
          fi=odfac(istep)
          do jstep=1,3
            xyz(jD)=xyz(jD)+dx
            call potproc(nD,xyz,V)
            val=val+fi*odfac(jstep)*V
          enddo
        enddo
        hess(iD,jD)=val/(4.d0*dx*dx)
      endif
      if(abs(mass-1.d0).lt.1.d-12) hess(iD,jD)=hess(iD,jD)**2
    enddo
  enddo
  return

end subroutine

subroutine weigh_matrix(n,mtx,wgt,wexp)

  implicit none

  integer,          intent(in)    :: n
  double precision, intent(inout) :: mtx(n,n)
  double precision, intent(in)    :: wgt
  double precision, intent(in)    :: wexp

  integer :: i,j
  double precision :: scal

  scal=wgt**wexp
  do i=1,n
    do j=1,n
      mtx(j,i)=scal*mtx(j,i)
    enddo
  enddo
  return

end subroutine

subroutine print_hessian(nD,hess,istep)

  implicit none

  integer,          intent(in) :: nD
  double precision, intent(in) :: hess(nD,nD)
  integer,          intent(in) :: istep

  integer :: iD,jD

  select case(istep)
    case(1)
      write(6,'(/1x,"HESSIAN",/1x,"-------")') 
    case(2)
      write(6,'(/1x,"MASS-WEIGHTED HESSIAN",/1x,"---------------------")') 
  end select
  do iD=1,nD
    write(6,'(1x,3F10.6)') (hess(jD,iD),jD=1,iD)
  enddo
  return

end subroutine

subroutine frequencies(nD,om,ylam,qco,efakt)

  implicit none

  integer,          intent(in)  :: nD
  double precision, intent(out) :: om(nD)
  double precision, intent(out) :: ylam(nD)
  double precision, intent(in)  :: qco(nD,nD)
  double precision, intent(in)  :: efakt

  integer :: iD,jD

  write(6,'(/1x,"FREQUENCIES AND NORMAL MODES")') 
  write(6,'( 1x,"----------------------------")') 
  do iD=1,nD 
    if(abs(ylam(iD)).lt.1.d-12) ylam(iD)=0.d0
    om(iD)=sqrt(abs(ylam(iD)))
    if(ylam(iD).lt.0.d0) then
      ylam(iD)=abs(ylam(iD))
      om(iD)=-om(iD)
    endif
    write(6,'(1x,I2,F10.3,3F10.6)') iD,om(iD)*efakt,(qco(jD,iD),jD=1,nD)
    if(ylam(iD).gt.1.d-12) then
      ylam(iD)=1.d0/sqrt(abs(om(iD)))
    else
      ylam(iD)=1.d0
    endif
  enddo
  return

end subroutine

subroutine isotropic_hessian(n,mtx,val)

  use mod_vibctrl, only: efakt

  implicit none

  integer,          intent(in)  :: n
  double precision, intent(out) :: mtx(n,n)
  double precision, intent(in)  :: val

  integer :: i

  do i=1,n
    mtx(i,i)=2*val/efakt
  enddo
  return

end subroutine
