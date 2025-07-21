subroutine init_grid(nD)

  use mod_grid_dat

  implicit none

  integer, intent(in) :: nD

  allocate(ngi(nD))
  ngi=0
  allocate(xmin(nD))
  xmin=9.d9
  allocate(xmax(nD))
  xmax=-9.d9
  allocate(dx(nD))
  dx=0.d0
  allocate(xscale(nD))
  ng=1
  dtau=1.d0
  return

end subroutine

subroutine setup_grid_poly(nD)

  use mod_vibctrl, only: its,conv
  use mod_grid_dat

  implicit none

  integer, intent(in) :: nD

  integer :: iD
  double precision, dimension(5) :: dat

  loop: do iD=1,nD
    read(5,*) dat
    ! activate autogrid
    if(dat(1).lt.0.d0) then
      its=nint(abs(dat(1)))
      conv=dat(2)
      ngi(iD)=0
      xmin(iD)=0.d0
      xmax(iD)=0.d0
      xscale=1.d0
      exit loop
    endif
    ngi(iD)=dat(1)
    xmin(iD)=dat(2)
    xmax(iD)=dat(3)
    dx(iD)=dat(4)
    if(ngi(iD).eq.0) then
      if(abs(dx(iD)).lt.1.d-9) then
        write(6,'(1x,"!!!ERROR!!! Missing step length in dimension:",I3)') iD
        write(6,'(1x,"            Input:",8f5.3)') dat
        call nvibterminate(iD) 
      endif
      ngi(iD)=1+(xmax(iD)-xmin(iD))/dx(iD)
    else
      if(ngi(iD).eq.0) then
        write(6,'(1x,"!!!ERROR!!! Missing number of points in dimension:",I3)') iD
        write(6,'(1x,"            Input:",8f5.3)') dat
        call nvibterminate(iD) 
      endif
      dx(iD)=(xmax(iD)-xmin(iD))/(ngi(iD)-1)
    endif
    ! cube is setup in atomic units therefore xscale only determines "direction"
    ! for printing...
    if(abs(dat(5)).lt.1.d-9) then
      xscale(id)=1.d0
    else
      xscale(id)=sign(1.d0,dat(5))
    endif
    ng=ng*ngi(iD)
    dtau=dtau*dx(iD)
  enddo loop
  return

end subroutine

subroutine setup_grid_list(cfile,nD)

  use mod_tools, only: fcheck,fcount
  use mod_grid_dat

  implicit none 
  
  character(len=*), intent(in) :: cfile
  integer,          intent(in) :: nD

  integer :: n

  call get_xscale(nD)
  call fcheck(trim(cfile))
  call fcount(trim(cfile),n)
  call get_grid_definition(trim(cfile),nD,n)
  call check_grid(nD,n)
  return  

end subroutine

subroutine setup_grid_cube(cfile,nD)

  implicit none 
  
  character(len=*), intent(in) :: cfile
  integer,          intent(in) :: nD

  return  

end subroutine

subroutine get_xscale(nD)

  use mod_conversion, only: factr
  use mod_grid_dat

  implicit none

  integer,          intent(in)    :: nD

  integer :: iD

  read(5,*) xscale
  do iD=1,nD
    select case(int(abs(xscale(iD))))
      case(0) ! coordinate in atomic units / bohr
        xscale(iD)=1.d0
      case(1) ! coordinate in atomic Angstrom
        xscale(iD)=1.d0/factr
      case default
        write(6,'(1x,"!!!ERROR!!! Coordinate unit definition not implemented:",I3,I3)') iD,int(abs(xscale(iD)))
        write(6,'(1x,"            Input:",3F10.0)') xscale
        call nvibterminate(nD)
    end select
  enddo
  return

end subroutine

subroutine get_grid_definition(cfile,nD,N)

  implicit none

  character(len=*), intent(in) :: cfile
  integer,          intent(in) :: nD
  integer,          intent(in) :: N

  integer :: i

  double precision, dimension(nD) :: co,cor
  double precision :: e

  open(unit=11,file=trim(cfile),status='OLD')
  do i=1,N
    read(11,*) co(1:nD),e
    call set_xmin_xmax(nD,co)
    if(i.gt.1) call calc_dx(nD,i,co,cor)
    cor=co
  enddo
  close(unit=11)
  return

end subroutine

subroutine set_xmin_xmax(nD,co)

  use mod_grid_dat

  implicit none

  integer,          intent(in)    :: nD
  double precision, intent(inout) :: co(nD)

  integer :: iD

  do iD=1,nD
    co(iD) = co(iD)*xscale(iD)
    if(co(iD).gt.xmax(id)) xmax(iD)=co(iD)
    if(co(iD).lt.xmin(id)) xmin(iD)=co(iD)
  enddo
  return

end subroutine

subroutine calc_dx(nD,N,co,cor)

  use mod_grid_dat

  implicit none

  integer,          intent(in) :: nD
  integer,          intent(in) :: N 
  double precision, intent(in) :: co(nD)
  double precision, intent(in) :: cor(nD)

  integer :: iD,ig
  

  do iD=1,nD
    if(abs(co(iD)-cor(iD)).lt.1.d-9) cycle
    if(dx(iD).gt.1.d-9) then
      if(N.gt.2.and.abs(abs(co(iD)-cor(iD))-dx(iD)).gt.1.d-9) then
        ! Protect against mistakenly interpreting "exact" multiples of step as error
        ig = nint(abs(co(iD)-cor(iD))/dx(iD))
        if(abs(co(iD)-cor(iD))/dx(iD)-ig.gt.1.d-9) then 
          write(6,'(1x,"!!!ERROR!!! Inconsistent step length:",I6,I3,2F10.6)') N,iD,abs(co(iD)-cor(iD)),dx(iD)
          write(6,'(1x,"            Input:",3F10.6)') co
          write(6,'(1x,"              Old:",3F10.6)') cor
          write(6,*) ig,abs(co(iD)-cor(iD))/dx(iD)
          stop
        endif
      endif
    endif
    if(dx(iD).lt.1.d-9) dx(iD)=abs(co(iD)-cor(iD))
    if(dx(iD)-abs(co(iD)-cor(iD)).gt.1.d-9) dx(iD)=abs(co(iD)-cor(iD))
  enddo
  return

end subroutine

subroutine check_grid(nD,N)

  use mod_grid_dat

  implicit none

  integer, intent(in) :: nD,N

  integer :: iD
  integer :: N_loc

  ! Volume element
  dtau=1.d0
  do iD=1,nD
    dtau = dtau*dx(iD)
  enddo
  if(dtau.lt.1.d-9) then
    write(6,'(1x,"!!!ERROR!!! No step length determinable for dimension:",I3," DX:",3F10.6)') iD,dx
    call nvibterminate(id)
  endif
  ! Number grid points per coordinate
  do iD=1,nD
    ngi(iD)=1+nint((xmax(iD)-xmin(iD))/dx(iD))
  enddo
  ! Direct product number of gridpoints
  N_loc=1
  do iD=1,nD
    N_loc = N_loc*ngi(iD)
  enddo
  ! Consistency check direct product
  if(N_loc.ne.N) then
    write(6,'(1x,"!!!ERROR!!! Provided grid is not a direct product:",2I6," NGI:",3I6)') N,N_loc,ngi
    call nvibterminate(N)
  endif
  ng=N
  return

end subroutine

subroutine convert_cor2ind(nD,cor,ind)

  use mod_grid_dat

  implicit none
 
  integer,          intent(in)  :: nD
  double precision, intent(in)  :: cor(nD)
  integer,          intent(out) :: ind(nD)

  integer :: iD

  ind=1
  do iD=1,nD
    ind(iD)=nint((cor(iD)*xscale(iD)-xmin(iD))/dx(iD))+1
  enddo
  return

end subroutine

subroutine convert_ind2cor(nD,ind,cor)

  use mod_grid_dat

  implicit none
 
  integer,          intent(in)  :: nD
  integer,          intent(in)  :: ind(nD)
  double precision, intent(out) :: cor(nD)

  integer :: iD

  cor=0.d0
  do iD=1,nD
    cor(iD)=(dble(ind(iD)-1)*dx(iD)+xmin(iD))/xscale(iD)
  enddo
  return

end subroutine

subroutine print_grid(nD,imethod,iprt)

  use mod_grid_dat

  implicit none

  integer, intent(in) :: nD
  integer, intent(in) :: imethod
  integer, intent(in) :: iprt

  character(len=3), dimension(2) :: cmethod=(/'DVR','FGH'/)

  integer :: iD

  write(6,'(/1x,"=====================")')
  write(6,'( 1x,A3," GRID CONSTRUCTION")') cmethod(imethod-1)
  write(6,'( 1x,"=====================")')
  write(6,'(/1x,"GRID POINTS PER COORD:",3I4)') ngi
  write(6,'(/1x,"TOTAL NUMBER:         ",I12)') ng
  if(iprt.eq.0) return
  write(6,'(/1x,"COORD","  MIN   ","  MAX   ","  STEP  ")')
  do iD=1,nD
    write(6,'(1x,I3,2x,3F8.3)') iD,xmin(iD),xmax(iD),dx(iD)
  enddo
  return

end subroutine

SUBROUTINE autogrid(nD,its,conv,efakt,iprt)

  use mod_vibctrl, only: mass
  use mod_grid_dat
  use mod_eig_dat
  use mod_ham_dat
  use mod_pot_dat

  implicit none

  integer,          intent(in) :: nd
  integer,          intent(in) :: its
  double precision, intent(in) :: conv
  double precision, intent(in) :: efakt
  integer,          intent(in) :: iprt

  integer :: i
  integer :: iopt
  integer :: id
  integer :: iter,jter 
  integer :: ieig
  integer :: iconv
  integer :: ngx
  integer :: ngi_opt(nD)

  double precision, dimension(its) :: evr,de
  double precision :: thr_conv
  double precision :: xmi
  double precision :: x_opt(nD)
  double precision :: dx_opt(nD)

  integer :: nci,ici

  if(its.eq.0) return
  call autosolve_head(2,its,conv,thr_conv)
  do id=1,nd
    call autosolve_1Dpot_count(nD,iD,nci)
!   allocate(ci(nci),ip(1,nci))
    call autosolve_1Dpot_extract(nD,iD,nci)
!   write(6,'(/1x,"EXTRACTED 1D POTENTIAL"/)')
!   do ici=1,nc
!     write(6,'(1x,I4,F15.10,3I3)') ici,cv(ici),pot(1:nD,ici)
!   enddo
!   write(6,*)
!   deallocate(ci,ip)
    call autogrid_iter_start(its,thr_conv,iter,ngx,xmi,de,evr)
    ! Fixed grid point density optimization
    iopt=1
    do 
      call autogrid_iter_step(nD,iD,iter,ngx,ngi_opt,xmi,x_opt,dx_opt,iopt)
      call init_hamiltonian(ngx,2,0)
      call build_Tkin_nD_sincDVR(1,ngi_opt(iD),ngx,dx_opt,mass)
      call build_Vpot_nD_DVR(1,ngi_opt(iD),ngx,-x_opt(iD),dx_opt(iD),xscale(iD),1)
!     Hmat = Tmat + Vmat
      call init_eigval(ngx,its,0)
      call diagonalize(ngx,Hmat,its,ev,xk,1)
!     do ieig=1,its
!       if(ieig.eq.1) then
!         write(6,'(1x,2I4,I4,F10.4,3F10.2)') id,iter,ngx,xmi,ev(ieig)*efakt,evr(ieig),ev(ieig)*efakt-evr(ieig)
!       else
!         write(6,'(1x,8x,14x,3F10.2)')  (ev(ieig)-ev(1))*efakt,evr(ieig)-evr(1),ev(ieig)*efakt-evr(ieig)
!       endif
!     enddo
      call autosolve_convergence(its,thr_conv,efakt,ngx,ev,de,evr,iconv)
      call reset_hamiltonian()
      if(iconv.eq.1) exit
      call reset_eigval()
    enddo
    call autogrid_mode_results(id,its,iter,ngi_opt(iD),x_opt(iD),ev,evr,de,iprt)
    call reset_eigval()
  enddo 
  call pop_potential(nD)
  ngi=ngi_opt
  xmin=-x_opt
  xmax= x_opt
  dx=dx_opt
  do id=1,nD
    ng=ng*ngi(iD)
    dtau=dtau*dx(iD)
  enddo
  return

end subroutine 

subroutine autogrid_iter_start(its,conv,iter,ngx,xmi,de,evr)

  implicit none

  integer,          intent(in)  :: its
  double precision, intent(in)  :: conv
  integer,          intent(out) :: iter
  integer,          intent(out) :: ngx
  double precision, intent(out) :: xmi
  double precision, intent(out) :: de(its)
  double precision, intent(out) :: evr(its)

  iter=0
  ngx=11
  xmi=0.4d0
  de=10*conv
  evr=0.d0
  return

end subroutine

subroutine autogrid_iter_step(nD,iD,iter,ngx,ngi,xm,xmi,dx,iopt)

  implicit none

  double precision, parameter :: gppx = 10

  integer,          intent(in)  :: nD,iD,iopt
  integer,          intent(out) :: iter
  integer,          intent(out) :: ngx,ngi(nD)
  double precision, intent(out) :: xm,xmi(nD)
  double precision, intent(out) :: dx(nD)

  iter=iter+1
  if(iopt.eq.1) then
    xm=xm+0.1d0
    xmi(iD)=xm
    ngx=nint(2*xm*gppx)+1
    ngi(iD)=ngx
  else
    ngx=nint(2*xm*(gppx-sign(1,iopt)*iter))+1
    ngi(iD)=ngx
  endif
    dx(iD)=2.d0*xm/dble(ngx-1)
  return

end subroutine
    
subroutine autogrid_mode_results(id,its,iter,ngx,xm,ev,evr,de,iprt)

  implicit none

  integer,                          intent(in)  :: id
  integer,                          intent(in)  :: its
  integer,                          intent(in)  :: iter,ngx
  double precision,                 intent(in)  :: xm
  double precision, dimension(its), intent(in)  :: ev,evr,de
  integer,                          intent(in)  :: iprt

  integer, save :: init=0
  integer :: ieig

  double precision :: e0,e0r

  if(iprt.eq.0) return
  if(init.eq.0) then
    init=1
    write(6,'(/1x,"MODE","  IT"," NGX","   XMI  ","      EV  ","      EVR ","    CONV  ")') 
  endif
  e0=ev(1)
  e0r=evr(1)
  do ieig=1,its
    if(ieig.eq.1) then
      write(6,'(1x,3I4,F8.4,2F10.2,F10.4)') id,iter,ngx,xm,ev(ieig),evr(ieig),de(ieig)
    else
      write(6,'(1x,20x,2F10.2,F10.4)') ev(ieig)-e0,evr(ieig)-e0r,de(ieig)
    endif
  enddo
  return

end subroutine

