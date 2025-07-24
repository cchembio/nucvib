subroutine setup_density()

  use mod_vibctrl
  use mod_grid_dat
  use mod_harm_dat
  use mod_den_dat, only: ndens

  implicit none

  double precision :: rconv

  if(ndens.eq.0) then
    if(iconst.ne.0) call setup_fbr_expectation(nD,ylam,qco,iprt,1)
    return
  endif
  select case (imethod)
    case(1) ! FBR based on polynomials (variable grid for density)
      call read_dens_data(nD,ndens,ylam,mass,qco)
      call setup_fbr_expectation(nD,ylam,qco,iprt,0)
    case(2:3) ! Sinc-DVR and FGH have a fixed grid so 
      call read_molecule(rconv)
      call set_cube(nD,ngi,xmin,xmax)
      call read_states(ndens)
  end select
  return

end subroutine

subroutine read_dens_data(nD,ndens,ylam,mass,qcoord)

  implicit none

  integer,          intent(in) :: nD
  integer,          intent(in) :: ndens
  double precision, intent(in) :: mass
  double precision, intent(in) :: ylam(nD)
  double precision, intent(in) :: qcoord(nD,nD)

  double precision :: rconv

  call read_molecule(rconv)
  call read_cube(nD,rconv)
  call read_states(ndens)
  call convert_ylam(nD,ylam)
  call convert_qcoord(nD,mass,qcoord)
  return

end subroutine

subroutine read_molecule(rconv)

  use mod_conversion, only: factr
  use mod_den_dat,    only: nat,xyz,ztag,zat 

  implicit none

  double precision, intent(inout) :: rconv

  integer :: iat,ixyz

  character(len=2) catom

  double precision :: rconv_loc
  double precision :: convert_atlab_to_charge

  double precision, allocatable :: tmp(:)

  read(5,*) nat
  rconv=1.d0
  if(nat.lt.0) then
    rconv=1.d0/factr
    nat=abs(nat)
  endif
  allocate(xyz(3,nat))
  allocate(ztag(nat))
  allocate(zat(nat))
  do iat=1,nat
    read(5,*) catom,(xyz(ixyz,iat),ixyz=1,3)
    call xStrUpCase(len(catom),catom,ztag(iat))
    zat(iat)=int(convert_atlab_to_charge(ztag(iat)))
    call dscal(3,rconv,xyz(:,iat),1)
  enddo
  return

end subroutine
!
subroutine read_cube(nD,rconv)

  use mod_den_dat 

  implicit none

  integer, intent(in) :: nD
  double precision, intent(in) :: rconv

  integer :: iD
 
  cube=0.d0
  ngrid=1
  isc=1
  do iD=1,nD 
    read(5,*) cube(1,iD),cube(2,iD),ngrid(iD),isc(iD)
    if(isc(iD).eq.0) isc(iD)=1
  enddo
  return

end subroutine

subroutine read_states(ndens)

  use mod_den_dat, only: dstates

  implicit none

  integer, intent(in) :: ndens
 
  allocate(dstates(ndens))
  read(5,*) dstates(1:ndens)
  return

end subroutine

subroutine convert_ylam(nD,ylam)

  use mod_den_dat

  implicit none
 
  integer,          intent(in) :: nD
  double precision, intent(in) :: ylam(nD)

  integer :: iD

  ! converts dimensioned Q into dimensionless q
  allocate(xlam(nD))
  do iD=1,nD
    xlam(iD)=1.d0/ylam(iD)
  enddo
  return

end subroutine

subroutine convert_qcoord(nD,mass,qcoord)

  use mod_tools, only: transpose_sqmat
  use mod_den_dat

  implicit none
 
  integer,          intent(in) :: nD
  double precision, intent(in) :: mass
  double precision, intent(in) :: qcoord(nD,nD)

  ! RCOORD transforms from massweighted cartesian displacements to 
  ! normal coordinates (with dimensions)
  allocate(rcoord(nD,nD))
  rcoord=qcoord
  call weigh_matrix(nD,rcoord,mass,0.5d0)
  call transpose_sqmat(nD,rcoord)
  return

end subroutine
!
subroutine set_cube(nD,ngi,xmin,xmax)

  use mod_den_dat 

  implicit none

  integer,          intent(in) :: nD
  integer,          intent(in) :: ngi(nD)
  double precision, intent(in) :: xmin(nD)
  double precision, intent(in) :: xmax(nD)

  integer :: iD
!
  cube=0.d0
  ngrid=1
  isc=1
  do iD=1,nD
    ngrid(iD)=ngi(iD)
    cube(1,iD)=xmin(iD)
    cube(2,iD)=xmax(iD)
  enddo
  return

end subroutine

subroutine print_fbr_density_analysis(nD,nbas,bas,ieig,wfu)

  use mod_conversion
  use mod_exp_dat

  implicit none

  integer,          intent(in) :: nD,nbas,ieig
  integer,          intent(in) :: bas(nD,nbas)
  double precision, intent(in) :: wfu(nbas)

  double precision, allocatable, dimension(:)     :: var
  double precision, allocatable, dimension(:,:)   :: cov
  double precision, allocatable, dimension(:,:)   :: cor
 
  write(6,'(/1x,"EXPECTATION VALUES NORMAL MODE SPACE"/)')
  call eval_q_expect(nD,nbas,wfu)
  call print_expect(' <Q> ',nD,1,qexp(1))
  call eval_q2_expect(nD,nbas,wfu)
  call print_expect('<Q^2>',nD,1,q2exp(1))
  allocate(var(nD))
  call build_q_var(nD,var)
  call print_expect(' VAR ',nD,1,var(1))
  if(nD.ge.2) then
    call eval_qq_expect(nD,nbas,wfu)
    allocate(cov(nD,nD))
    call build_q_cov(nD,var,cov)
    call print_expect(' COV ',nD,nD,cov(1,1))
    allocate(cor(nD,nD))
    call build_cor(nD,var,cov,cor)
    call print_expect(' COR ',nD,nD,cor(1,1))
  endif
  write(6,'(/1x,"EXPECTATION VALUES CARTESIAN SPACE [Ang]"/)')
  call eval_x_expect(nD,nbas,wfu)
  call dscal(nD,factr,xexp(1),1)
  call print_expect(' <X> ',nD,1,xexp(1))
  call eval_x2_expect(nD,nbas,wfu)
  call print_expect('<X^2>',nD,1,x2exp(1))
  call build_x_var(nD,var)
  call dscal(nD,factr*factr,var(1),1)
  call print_expect(' VAR ',nD,1,var(1))
  if(nD.ge.2) then
    call eval_xy_expect(nD,nbas,wfu)
    call build_x_cov(nD,var,cov)
    call print_expect('COV',nD,nD,cov(1,1))
    call build_cor(nD,var,cov,cor)
    call print_expect('COR',nD,nD,cor(1,1))
    deallocate(cov,cor)
  endif
  deallocate(var)
  call fbr_density(ieig,nD,nbas,bas,wfu,qexp)

end subroutine

subroutine fbr_density(ieig,nD,nbas,bas,wfu,qexp)

  use mod_tools, only: vmult
  use mod_conversion, only: factr
  use mod_vibctrl, only: mass
  use mod_den_dat

  implicit none
  
  integer, parameter :: iun=11

  integer,          intent(in) :: ieig
  integer,          intent(in) :: nD
  integer,          intent(in) :: nbas
  integer,          intent(in) :: bas(nD,nbas)
  double precision, intent(in) :: wfu(nbas)
  double precision, intent(in) :: qexp(nD)

  integer :: ix,iy,iz
  integer :: nn,n1,n2,n3
  integer :: nz,icnt
  integer :: iD,jD,kD,ibas
  integer :: igm(3)
 
  double precision :: step(3)
  double precision :: dr(3)
  double precision :: dx(3)
  double precision :: xq(3)
  double precision :: q(3)
  double precision :: dq(3)

  double precision :: y,wt,hhh
  double precision :: dqqq,dxyz
  double precision :: dens,sum_dens
  double precision :: maxdens

  character(len=18) :: cfile
  character(len=50) :: cwfu 
  character(len=3)  :: cnum
  
  call make_steps(nD,ngrid,cube,step)
  write(cnum,'(I3)') ieig-1
  write(cfile,'("dens_state",A,".cube")') trim(adjustl(cnum))
  open(unit=iun,file=trim(cfile),status='REPLACE')
  call make_cube_header(iun,nD,cube,ngrid,step,nat,zat,xyz)
  ! Setup volume element for integration
  dx=step
  call dscal(nD,sqrt(mass),dx,1)
  call dgemv('N',nD,nD,1.d0,rcoord,nD,dx,1,0.d0,xq,1)
  call vmult(nD,xq,xlam,dq)
  if(mass.le.1.d0) dq=dx
  dqqq=1.d0
  dxyz=1.d0
  do ix=1,nD
    dxyz=dxyz*step(ix)
    dqqq=dqqq*dq(ix)
  enddo
! dxyz=1.d0/sqrt(dqqq)
  ! Initialize the inertia tensor
  T=0.d0
  ! loop over dimensions
  icnt=0
  dr(1)=cube(1,1)-step(1)
  sum_dens=0.d0
  maxdens=0.d0
  do ix=1,ngrid(1)
    dr(1)=dr(1)+step(1)
    if(abs(dr(1)).lt.1.d-9) dr(1)=0.d0
    dr(2)=cube(1,2)-step(2)
    do iy=1,ngrid(2)
      dr(2)=dr(2)+step(2)
      if(abs(dr(2)).lt.1.d-9) dr(2)=0.d0
      dr(3)=cube(1,3)-step(3)
      do iz=1,ngrid(3)
        dr(3)=dr(3)+step(3)
        if(abs(dr(3)).lt.1.d-9) dr(3)=0.d0
        do iD=1,nD
          dx(iD)=isc(iD)*dr(iD)
          if(abs(dx(iD)).lt.1.d-9) dx(iD)=0.d0
        enddo
        call dscal(3,sqrt(mass),dx,1)
        call dgemv('N',nD,nD,1.d0,rcoord,nD,dx,1,0.d0,xq,1)
        call vmult(3,xq,xlam,q)
        if(mass.le.1.d0) q=dx
        call eval_dens(nD,nbas,q,bas,wfu,y,dens)
        sum_dens=sum_dens+dens*dqqq
        if(dens.gt.maxdens) then
          maxdens=dens
          igm(1)=ix
          igm(2)=iy
          igm(3)=iz
        endif
        ! check where in the cube we are by looking for zero's in the
        ! H-coordinates
        nz=count(abs(dr).gt.1.d-9) 
!       write(60,'(3F12.6,6F15.6,2E13.5,I5)') dr,xq,q,y,dens,nz
        select case (nz)
          case (0) ! 
            do iD=1,nD
              call psi_dens_dump_1D(ieig,nD,iD,dr,y*sqrt(dqqq)/sqrt(dxyz),dens*dqqq/dxyz)
            enddo
            do iD=1,nD-1
              do jD=iD+1,nD
                call psi_dens_dump_2D(ieig,nD,iD,jD,dr,y*sqrt(dqqq)/sqrt(dxyz),dens*dqqq/dxyz)
              enddo
            enddo
!           write(61,'(3F12.6,6F15.6,2E13.5,I5)') dr,xq,q,y,dens,nz
            dens0=dens
          case (1) ! on axis density
            do iD=1,nD
              if(abs(dr(iD)).gt.1.d-9) exit
            enddo 
            call psi_dens_dump_1D(ieig,nD,iD,dr,y*sqrt(dqqq)/sqrt(dxyz),dens*dqqq/dxyz)
            do jD=1,nD
              if(jD.eq.iD) cycle
              if(iD.lt.jD) then
                call psi_dens_dump_2D(ieig,nD,iD,jD,dr,y*sqrt(dqqq)/sqrt(dxyz),dens*dqqq/dxyz) 
              else
                call psi_dens_dump_2D(ieig,nD,jD,iD,dr,y*sqrt(dqqq)/sqrt(dxyz),dens*dqqq/dxyz) 
              endif
            enddo
          case (2) ! in plane
            iD=0
            jD=0
            do kD=1,nD
              if(abs(dr(kD)).gt.1.d-9) then
                if(iD.eq.0) then
                  iD=kD
                else
                  jD=kD
                endif
              endif
              if(iD*jD.gt.0) exit
            enddo 
            call psi_dens_dump_2D(ieig,nD,iD,jD,dr,y*sqrt(dqqq)/sqrt(dxyz),dens*dqqq/dxyz)
        end select
        ! always write to the cube-file
        icnt=icnt+1
        if(icnt.gt.6) then
          icnt=1
          if(nD.eq.3) write(iun,*)
        endif
        if(nD.eq.3) write(iun,'(ES17.10E2,1x)',advance='NO') dens*dqqq/dxyz
        if(nD.eq.3) call calc_inertia(dens*dqqq/dxyz,dr,T)
      enddo 
      icnt=0
      if(nD.eq.3) write(iun,*)
    enddo
  enddo 
  call dump_fbr_wfu(nD,nbas,bas,ieig-1,wfu)
  write(6,'( 1x,"DENSITY DUMPED               FILE: ",A)') cfile
  write(6,'( 1x,"                       INTEGRATED:", F10.4)') sum_dens
  write(6,'( 1x,"                        AT ORIGIN:",2F10.4)') dens0,dens0*dqqq/dxyz
  call eval_dens(nD,nbas,qexp,bas,wfu,y,densq)
  write(6,'( 1x,"                        AT EXPECT:",2F10.4)') densq,densq*dqqq/dxyz
  write(6,'( 1x,"                     NEAR MAXIMUM:",2F10.4)') maxdens,maxdens*dqqq/dxyz
  if(nD.lt.3) return
  write(6,'(/1x,"SHAPE ANALYSIS",/1x)')
  write(6,'(1x,"INERTIA TENSOR:",1x)',advance='NO')
  do iD=1,3
    do jD=1,3
      if(abs(t(jD,iD)).lt.1.d-12) t(jD,iD)=0.d0
      write(6,'(ES16.6)',advance='NO') t(jD,iD)
    enddo
    if(iD.lt.3) write(6,'(/1x,16x)',advance='NO')
  enddo
  write(6,*)
  call diagonalize(3,T,3,Ie,Ck,1)
  write(6,'(/1x,"   EIGENVALUES:",1x,3ES16.6)') ie
  write(6,'(/1x,"  EIGENVECTORS:",1x)',advance='NO')
  do iD=1,3
    do jD=1,3
      write(6,'(F16.10)',advance='NO') Ck(iD,jD)
    enddo
    if(iD.lt.3) write(6,'(/1x,16x)',advance='NO')
  enddo
  write(6,*)
  call calc_rotconst(ie,be)
  call calc_asym(be,itop,x)
  write(6,'(/1x,"   ASYMM PARAM:",1x,F12.6,4x)',advance='NO') x
  if(x.lt.-0.5.and.abs(-1.d0-x).gt.1.d-7) then
    write(6,'(1x,"NEAR PROLATE")')
  else if(x.gt.0.5.and.abs(1.d0-x).gt.1.d-7) then
    write(6,'(1x,"NEAR OBLATE")')
  else if(abs(-1.d0-x).le.1.d-7) then
    write(6,'(1x,"PROLATE")')
  else if(abs(1.d0-x).le.1.d-7) then
    write(6,'(1x,"OBLATE")')
  else if(itop.ne.4) then
    write(6,'(1x,"ASYMMETRIC")')
  else
    write(6,'(1x,"SPHERICAL")')
  endif
  call calc_second(ie,p)
  write(6,'(/1x,"SECOND MOMENTS:",1x,3ES16.6)') p
  call calc_aspheric(ie,a)
  write(6,'(/1x,"   ASPHERICITY:",1x,ES16.6)') a
  return

end subroutine

subroutine print_dvr_density_analysis(nD,ngi,ng,ieig,wfu)

  use mod_tools,      only: phase_convention
  use mod_conversion, only: factr
  use mod_grid_dat,   only: dtau
  use mod_exp_dat

  implicit none

  integer,          intent(in)    :: nD,ng,ieig
  integer,          intent(in)    :: ngi(nD)
  double precision, intent(inout) :: wfu(ng)

  double precision, allocatable, dimension(:)     :: var
  double precision, allocatable, dimension(:,:)   :: cov
  double precision, allocatable, dimension(:,:)   :: cor

  integer :: iD,jD,ij

  double precision :: tmp(nD)
 
  call phase_convention(ng,1,wfu(1))
  call normalize_dvr_wfu(ng,wfu,dtau)
  write(6,'(/1x,"EXPECTATION VALUES [Ang]"/)')
  if(.not.allocated(xexp)) allocate(xexp(nD))
  if(.not.allocated(x2exp)) allocate(x2exp(nD))
  if(nD.ge.2.and..not.allocated(xyexp)) allocate(xyexp(nD))
  call eval_expect_dvr(nD,ngi,ng,wfu)
  call dscal(nD,factr,xexp(1),1)
  call dscal(nD,factr*factr,x2exp(1),1)
  call print_expect('<X>',nD,1,xexp(1))
  allocate(var(nD))
  call build_x_var(nD,var)
  call print_expect('VAR',nD,1,var(1))
  if(nD.ge.2) then
    call dscal(nD,factr*factr,xyexp(1),1)
    allocate(cov(nD,nD))
    call build_x_cov(nD,var,cov)
    call print_expect('COV',nD,nD,cov(1,1))
    allocate(cor(nD,nD))
    call build_cor(nD,var,cov,cor)
    call print_expect('COR',nD,nD,cor(1,1))
    deallocate(cov,cor)
  endif
  deallocate(var)
  write(6,*) "I AM HERE!"
  flush(6)
  call dvr_density(ieig,nD,ngi,ng,wfu,xexp)
  return
  
end subroutine

subroutine dvr_density(ieig,nD,ngi,ng,wfu,xexp)

  use mod_tools, only: vmult
  use mod_conversion, only: factr
  use mod_grid_dat, only: dx
  use mod_eig_dat, only: grid_map
  use mod_den_dat

  implicit none
  
  integer, parameter :: iun=11

  integer,          intent(in) :: ieig
  integer,          intent(in) :: nD
  integer,          intent(in) :: ngi(nD)
  integer,          intent(in) :: ng
  double precision, intent(in) :: wfu(ng)
  double precision, intent(in) :: xexp(nD)

  integer :: icnt
  integer :: ig0(3),igm(3),ige(3)
  integer :: ix,iy,iz
  integer :: nz
  integer :: idx
  integer :: iD,jD,kD
 
  double precision :: step(3)
  double precision :: dR(3)
  double precision :: sdR(3)

  double precision :: y,dxyz
  double precision :: rms,minrms0,minrmse
  double precision :: dens
  double precision :: maxdens
  double precision :: sum_dens

  character(len=18) :: cfile
  character(len=3)  :: cnum
  
! call make_steps(nD,ngrid,cube,step)
  write(cnum,'(I3)') ieig-1
  write(cfile,'("dens_state",A,".cube")') trim(adjustl(cnum))
  open(unit=iun,file=trim(cfile),status='REPLACE')
  call make_cube_header(iun,nD,cube,ngrid,step,nat,zat,xyz)
  ! Setup volume element for integration
  step=0.d0
  step(1:nD)=dx(1:nD)
  dxyz=1.d0
  do ix=1,nD
    dxyz=dxyz*step(ix)
  enddo
  T=0.d0
  ! loop over dimensions
  icnt=0
  dR(1)=cube(1,1)-step(1)
  dens0=0.d0
  sum_dens=0.d0
  minrms0=9.d9
  minrmse=9.d9
  maxdens=0.d0
  do ix=1,ngrid(1)
    dR(1)=dR(1)+step(1)
    if(abs(dR(1)).lt.1.d-9) dR(1)=0.d0
    dR(2)=cube(1,2)-step(2)
    do iy=1,ngrid(2)
      dR(2)=dR(2)+step(2)
      if(abs(dR(2)).lt.1.d-9) dR(2)=0.d0
      dR(3)=cube(1,3)-step(3)
      do iz=1,ngrid(3)
        dR(3)=dR(3)+step(3)
        if(abs(dR(3)).lt.1.d-9) dR(3)=0.d0
        do iD=1,nD
          sdR(iD)=isc(iD)*dR(iD)
          if(abs(sdR(iD)).lt.1.d-9) sdR(iD)=0.d0
        enddo
        idx=grid_map(ix,iy,iz)
        y=wfu(idx)
        dens=y*y
        sum_dens=sum_dens+dens*dxyz
        ! Find grid point closest to xexp
        rms=sqrt(sum((dR(1:nD)-xexp(1:nD))**2)/3.d0)
        if(rms.lt.minrmse) then
          minrmse=rms
          ige(1)=ix
          ige(2)=iy
          ige(3)=iz
        endif
        ! Find grid point closest to xexp
        rms=sqrt(sum((dR)**2)/3.d0)
        if(rms.lt.minrms0) then
          minrms0=rms
          ig0(1)=ix
          ig0(2)=iy
          ig0(3)=iz
        endif
        ! Find grid point with max density
        if(dens.gt.maxdens) then
          maxdens=dens
          igm(1)=ix
          igm(2)=iy
          igm(3)=iz
        endif
        ! check where in the cube we are by looking for zero's in coords
        nz=count(abs(sdR).gt.1.d-9) 
        select case (nz)
          case (0) ! 
            do iD=1,nD
              call psi_dens_dump_1D(ieig,nD,iD,sdR,y,dens)
            enddo
            do iD=1,nD-1
              do jD=iD+1,nD
                call psi_dens_dump_2D(ieig,nD,iD,jD,sdR,y,dens)
              enddo
            enddo
!           write(61,'(3F12.6,6F15.6,2E13.5,I5)') dr,xq,q,y,dens,nz
            dens0=dens
          case (1) ! on axis density
            do iD=1,nD
              if(abs(sdR(iD)).gt.1.d-9) exit
            enddo 
            call psi_dens_dump_1D(ieig,nD,iD,sdR,y,dens)
            do jD=1,nD
              if(jD.eq.iD) cycle
              if(iD.lt.jD) then
                call psi_dens_dump_2D(ieig,nD,iD,jD,sdR,y,dens) 
              else
                call psi_dens_dump_2D(ieig,nD,jD,iD,sdR,y,dens) 
              endif
            enddo
          case (2) ! in plane
            iD=0
            jD=0
            do kD=1,nD
              if(abs(sdR(kD)).gt.1.d-9) then
                if(iD.eq.0) then
                  iD=kD
                else
                  jD=kD
                endif
              endif
              if(iD*jD.gt.0) exit
            enddo 
            call psi_dens_dump_2D(ieig,nD,iD,jD,sdR,y,dens)
        end select
        ! always write to the cube-file (if we have 3D data)
        icnt=icnt+1
        if(icnt.gt.6) then
          icnt=1
          if(nD.eq.3) write(iun,*)
        endif
        if(nD.eq.3) write(iun,'(ES17.10E2,1x)',advance='NO') dens
        if(nD.eq.3) call calc_inertia(dens*dxyz,dR,T)
      enddo 
      icnt=0
      if(nD.eq.3) write(iun,*)
    enddo
  enddo
  write(6,'(/1x,"DENSITY DUMPED               FILE: ",A)') trim(cfile)
  write(6,'( 1x,"                       INTEGRATED:",F10.4)') sum_dens
  idx=grid_map(ig0(1),ig0(2),ig0(3))
  dens0=wfu(idx)*wfu(idx)
  do iD=1,nD
    dR(iD)=cube(1,iD)+(ig0(iD)-1)*step(iD)
  enddo
  write(6,'( 1x,"                      NEAR ORIGIN:",F10.4," COORD:",3F10.6)') dens0,dR(1:nD)*factr
  idx=grid_map(ige(1),ige(2),ige(3))
  densx=wfu(idx)*wfu(idx)
  do iD=1,nD
    dR(iD)=cube(1,iD)+(ige(iD)-1)*step(iD)
  enddo
  write(6,'( 1x,"                      NEAR EXPECT:",F10.4," COORD:",3F10.6)') densx,dR(1:nD)*factr
  do iD=1,nD
    dR(iD)=cube(1,iD)+(ige(iD)-1)*step(iD)
  enddo
  write(6,'( 1x,"                     NEAR MAXIMUM:",F10.4," COORD:",3F10.6)') maxdens,dR(1:nD)*factr
  !
  if(nD.lt.3) return
  write(6,'(/1x,"SHAPE ANALYSIS",/1x)')
  write(6,'(1x,"INERTIA TENSOR:",1x)',advance='NO')
  do iD=1,3
    do jD=1,3
      if(abs(t(jD,iD)).lt.1.d-12) t(jD,iD)=0.d0
      write(6,'(ES16.6)',advance='NO') t(jD,iD)
    enddo
    if(iD.lt.3) write(6,'(/1x,16x)',advance='NO')
  enddo
  write(6,*)
  call diagonalize(3,T,3,Ie,Ck,1)
  write(6,'(/1x,"   EIGENVALUES:",1x,3ES16.6)') ie
  write(6,'(/1x,"  EIGENVECTORS:",1x)',advance='NO')
  do iD=1,3
    do jD=1,3
      write(6,'(F16.10)',advance='NO') Ck(iD,jD)
    enddo
    if(iD.lt.3) write(6,'(/1x,16x)',advance='NO')
  enddo
  write(6,*)
  call calc_rotconst(ie,be)
  call calc_asym(be,itop,x)
  write(6,'(/1x,"   ASYMM PARAM:",1x,F12.6,4x)',advance='NO') x
  if(x.lt.-0.5.and.abs(-1.d0-x).gt.1.d-7) then
    write(6,'(1x,"NEAR PROLATE")')
  else if(x.gt.0.5.and.abs(1.d0-x).gt.1.d-7) then
    write(6,'(1x,"NEAR OBLATE")')
  else if(abs(-1.d0-x).le.1.d-7) then
    write(6,'(1x,"PROLATE")')
  else if(abs(1.d0-x).le.1.d-7) then
    write(6,'(1x,"OBLATE")')
  else if(itop.ne.4) then
    write(6,'(1x,"ASYMMETRIC")')
  else
    write(6,'(1x,"SPHERICAL")')
  endif
  call calc_second(ie,p)
  write(6,'(/1x,"SECOND MOMENTS:",1x,3ES16.6)') p
  call calc_aspheric(ie,a)
  write(6,'(/1x,"   ASPHERICITY:",1x,ES16.6)') a
  return

end subroutine


subroutine make_steps(nD,ngrid,cube,step)

  implicit none

  integer,          intent(in)  :: nD
  integer,          intent(in)  :: ngrid(nD)
  double precision, intent(in)  :: cube(2,nD)
  double precision, intent(out) :: step(nD)

  integer :: iD

  do iD=1,nD
    step(iD)=(cube(2,iD)-cube(1,iD))/(ngrid(iD)-1)
  enddo
  return

end subroutine

subroutine make_cube_header(iun,nD,cube,ngrid,step,nat,zat,xyz)

  implicit none

  integer,          intent(in)  :: iun
  integer,          intent(in)  :: nD
  integer,          intent(in)  :: nat
  double precision, intent(in)  :: cube(2,3)
  integer,          intent(in)  :: ngrid(3)
  double precision, intent(in)  :: step(nd)
  integer,          intent(in)  :: zat(nat)
  double precision, intent(in)  :: xyz(3,nat)

  character(len=7) :: cnum

  integer :: iD,jD
  integer :: iat,ixyz

  write(iun,'("CUBE STYLE HEADER")')
  write(iun,'("OUTER LOOP: X, MIDDLE LOOP: Y, INNER LOOP: Z")')
  write(cnum,'(I7)') nat
  write(iun,'(A7,3F14.10)') adjustl(cnum),(cube(1,iD),id=1,3)
  do iD=1,nD
    write(cnum,'(I7)') ngrid(iD)
    write(iun,'(A7)',advance='NO') adjustl(cnum)
    do jD=1,nD
      if(jD.eq.iD) then
        write(iun,'(F14.10)',advance='NO') step(iD)
      else
        write(iun,'(F14.10)',advance='NO') 0.d0
      endif
    enddo
    write(iun,*)
  enddo
  do iat=1,nat
    write(cnum,'(I7)') zat(iat)
    write(iun,'(A7,F14.10,3F14.10)') adjustl(cnum),0.d0,(xyz(ixyz,iat),ixyz=1,3)
  enddo
  return

end subroutine

subroutine min_max_q_dens(nD,iD,qm,nbas,bas,wfu)

  use mod_hermite, only: her

  implicit none
 
  double precision, parameter :: thr_dens = 1.d-9
  integer,          parameter :: thr_cnt  = 5
 
  double precision :: dq=0.01d0

  integer,          intent(in)  :: nD,iD,nbas
  integer,          intent(in)  :: bas(nD,nbas)
  double precision, intent(out) :: qm(2)  
  double precision, intent(in)  :: wfu(nbas)

  character(len=1), dimension(2) :: cmp=(/'-','+'/)

  integer :: is,ip,jp,jD,ibas
  integer :: n1,n2,n3

  double precision :: q(nD)
  double precision :: y,hhh,wt
  double precision :: dens,dmax,drel

  integer, save :: iun=10

  if(iD.eq.3) iun=iun+1
  q=0.d0
  write(6,'(1x,I3)',advance='NO') iD
  do is=1,2 ! -/+ direction
    q(iD)=(-1.d0)**(is+1)*dq
    dmax=-1.d0
    ip=0
    jp=0
    do
      ip=ip+1
      q(iD)=q(iD)+(-1.d0)**is*dq
      wt=0.d0
      do jD=1,nD
        wt=wt+q(jD)*q(jD)
      enddo
      wt=exp(-wt/2.d0)
      y=0.d0
      do ibas=1,nbas 
        n1=bas(1,ibas)-1
        n2=bas(2,ibas)-1
        n3=bas(3,ibas)-1
        hhh=HER(q(1),n1)*HER(q(2),n2)*HER(q(3),n3)
        y=y+wfu(ibas)*hhh*wt
      enddo
      dens=y*y
      if(iD.eq.3) then
        write(iun,'(F10.6,3D15.6)') q(iD),y,dens,dmax
      endif
      if(dens.gt.dmax) then
        dmax=dens
        cycle
      endif
      if(ip.eq.1) cycle
      drel=dens/dmax
      if(drel.lt.thr_dens) jp=jp+1
      if(jp.gt.thr_cnt) exit
    enddo
    qm(is)=q(iD)
    write(6,'(" Q",A1,":",F10.6," D:",2D15.6)',advance='NO') cmp(is),q(iD),dens,dmax
  enddo
  write(6,*)

end subroutine

subroutine psi_dens_dump_1D(ieig,nD,iD,dr,psi,dens)

  implicit none 

  integer, intent(in) :: ieig
  integer, intent(in) :: nD
  integer, intent(in) :: iD
  double precision, intent(in) :: dr(nD)
  double precision, intent(in) :: psi
  double precision, intent(in) :: dens

  logical :: lexist

  character(len=3)               :: cnum
  character(len=1), dimension(3) :: cxyz=(/'x','y','z'/)
  character(len=15)              :: cfile

  integer, save, dimension(3) :: init=(/0,0,0/)

  write(cnum,'(I3)') ieig-1
  write(cfile,'("dens_state",A,".",A1)') trim(adjustl(cnum)),cxyz(iD)
  inquire(file=trim(cfile),exist=lexist)
  if(lexist) then
    if(init(iD).eq.0) then
      init(iD)=1
      open(unit=12,file=trim(cfile),status='OLD')
      close(12,status='DELETE')
      open(unit=12,file=trim(cfile),status='NEW')
    else
      open(unit=12,file=trim(cfile),status='OLD',access='APPEND')
    endif
  else
    init(iD)=1
    open(unit=12,file=trim(cfile),status='NEW')
  endif
  write(12,'(F14.10,2F15.10,2ES20.10E2)') dr(iD),psi,dens,psi,dens
  close(12)

end subroutine

subroutine psi_dens_dump_2D(ieig,nD,iD,jD,dr,psi,dens)

  implicit none 

  integer, intent(in) :: ieig
  integer, intent(in) :: nD
  integer, intent(in) :: iD,jD
  double precision, intent(in) :: dr(nD)
  double precision, intent(in) :: psi
  double precision, intent(in) :: dens

  logical :: lexist

  character(len=3)               :: cnum
  character(len=1), dimension(3) :: cxyz=(/'x','y','z'/)
  character(len=16)              :: cfile

  integer, save, dimension(3,3)  :: init=RESHAPE((/1,0,0,0,1,0,0,0,1/),shape(init))

  write(cnum,'(I3)') ieig-1
  write(cfile,'("dens_state",A,".",A1,A1)') trim(adjustl(cnum)),cxyz(iD),cxyz(jD)
  inquire(file=trim(cfile),exist=lexist)
  if(lexist) then
    if(init(iD,jD).eq.0) then
      init(iD,jD)=1
      init(jD,iD)=1
      open(unit=12,file=trim(cfile),status='OLD')
      close(12,status='DELETE')
      open(unit=12,file=trim(cfile),status='NEW')
    else
      open(unit=12,file=trim(cfile),status='OLD',access='APPEND')
    endif
  else
    init(iD,jD)=1
    init(jD,iD)=1
    open(unit=12,file=trim(cfile),status='NEW')
  endif
  write(12,'(2F14.10,2F15.10,2ES17.10E2)') dr(iD),dr(jD),psi,dens,psi,dens
  close(12)

end subroutine

subroutine eval_dens(nk,nb,q,bas,wfu,y,dens)

  use mod_hermite, only: her

  implicit none

  integer,          intent(in)  :: nk,nb
  double precision, intent(in)  :: q(nk)
  integer,          intent(in)  :: bas(nk,nb)
  double precision, intent(in)  :: wfu(nb)
  double precision, intent(out) :: y
  double precision, intent(out) :: dens

  integer          :: ik,ib,ip
  double precision :: wt
  double precision :: hhh

  wt=0.d0
  do ik=1,nk
    wt=wt+q(ik)*q(ik)
  enddo
  wt=exp(-wt/2.d0)
  y=0.d0
  do ib=1,nb
    hhh=1.d0
    do ik=1,nk
      ip=bas(ik,ib)-1
      hhh=hhh*her(q(ik),ip)
    enddo
    y=y+wfu(ib)*hhh*wt
  enddo
  dens=y*y
  return

end subroutine

SUBROUTINE calc_inertia(d,ac,tm)

  implicit none

  double precision :: d
  double precision, dimension(3)   :: ac
  double precision, dimension(3,3) :: tm

  integer :: ic,jc

  tm(1,1) = tm(1,1) + (ac(2)*ac(2) + ac(3)*ac(3))*d
  tm(2,1) = tm(2,1) - ac(1)*ac(2)*d
  tm(2,2) = tm(2,2) + (ac(1)*ac(1) + ac(3)*ac(3))*d
  tm(3,1) = tm(3,1) - ac(1)*ac(3)*d
  tm(3,2) = tm(3,2) - ac(2)*ac(3)*d
  tm(3,3) = tm(3,3) + (ac(1)*ac(1) + ac(2)*ac(2))*d
  do ic=1,3
    do jc=1,ic
      tm(jc,ic)=tm(ic,jc)
    enddo
  enddo
  return

end subroutine 

SUBROUTINE calc_rotconst(ie,be)

  implicit none

  double precision, dimension(3) :: ie
  double precision, dimension(3) :: be

  integer :: iabc

  do iabc=1,3 
    be(iabc)=1.d0/(2.d0*ie(iabc))
  enddo
  return

end subroutine 

SUBROUTINE calc_asym(abc,itop,x)

  implicit none

  integer :: isig,itop
  double precision, dimension(3) :: abc

  double precision :: x
  character(len=7), dimension(2) :: ctop=(/"PROLATE"," OBLATE"/)

  if((abc(1)-abc(3)).lt.1.d-9) then
    x=0.d0
    itop=4
    return
  endif
  x=(2*abc(2)-abc(1)-abc(3))/(abc(1)-abc(3))
  if(abs(x).gt.0.5d0) then
    isig=sign(1.d0,x)
    select case (isig)
      case (-1)
        itop=1 
      case (+1)
        itop=3 
    end select
  else
    itop=2     
  endif
  return

END SUBROUTINE

subroutine calc_second(ie,p)

  implicit none

  double precision, dimension(3) :: ie
  double precision, dimension(3) :: p

  p(1)=(ie(2)+ie(3)-ie(1))/2
  p(2)=(ie(3)+ie(1)-ie(2))/2
  p(3)=(ie(1)+ie(2)-ie(3))/2
  return

end subroutine

subroutine calc_aspheric(ie,b)

  implicit none

  double precision, dimension(3) :: ie
  double precision :: b

  b=(ie(1)-ie(2))**2 + (ie(1)-ie(3))**2 + (ie(2)-ie(3))**2
  b=0.5d0*b
  return

end subroutine

subroutine dump_fbr_wfu(nD,nB,basis,istate,wfu)

  implicit none

  integer,          intent(in)  :: nD,nB
  integer,          intent(in)  :: istate
  integer,          intent(in)  :: basis(nD,nB)
  double precision, intent(in)  :: wfu(nB)

  character(len=50) :: cfile
  character(len=3)  :: cnum

  integer :: iB,iD

  write(cnum,'(I3)') istate
  write(cfile,'("state",A,"_fbr.wfu")') trim(adjustl(cnum))
  open(unit=20,file=trim(cfile),status='REPLACE')
  do iB=1,nB
    write(20,'(I6,2F24.16)',advance='NO') iB,wfu(iB),wfu(iB)*wfu(iB)
    do iD=1,nD
      write(20,'(I4)',advance='NO') basis(iD,iB)-1
    enddo
    write(20,*)
  enddo
  close(unit=20)
  write(6,'(/1x,"FBR WAVE FUNCTION DUMPED     FILE: ",A)') cfile
  return

end subroutine
