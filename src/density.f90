module mod_density

  use mod_hermite, only: her
  use mod_tools

  implicit none

  integer,          parameter :: thr_cnt=20
  double precision, parameter :: thr_dens=0.005d0

  integer :: nat,iat,ixyz
  integer :: iquant
  double precision :: xmass
  double precision, allocatable, dimension(:,:) :: xyz
  character(len=2), allocatable, dimension(:)   :: ztag
  integer,          allocatable, dimension(:)   :: zat
  double precision, allocatable, dimension(:,:) :: cube
  integer,          allocatable, dimension(:)   :: ngrid
  integer,          allocatable, dimension(:)   :: isc
  double precision, allocatable, dimension(:)   :: xlam
  double precision, allocatable, dimension(:,:) :: rcoord

  double precision :: dens0,densq

  ! Shape analysis
  double precision :: T(3,3)
  double precision :: Ie(3),Be(3)
  double precision :: Ck(3,3)
  double precision :: P(3)
  integer :: itop
  double precision :: x
  double precision :: a

contains

subroutine convert_ylam(nko,ylam)

  implicit none
 
  integer,          intent(in) :: nko
  double precision, intent(in) :: ylam(nko)

  integer :: iko

  ! converts dimensioned Q into dimensionless q
  allocate(xlam(nko))
  do iko=1,nko
    xlam(iko)=1.d0/ylam(iko)
  enddo
  return

end subroutine

subroutine convert_qcoord(nko,mass,qcoord)

  implicit none
 
  integer,          intent(in) :: nko
  double precision, intent(in) :: mass
  double precision, intent(in) :: qcoord(nko,nko)

  integer :: iko,jko,kko

  double precision :: su,help(nko,nko)

  ! Mass-weight qcoord
  xmass=mass
  allocate(rcoord(nko,nko))
  rcoord=0.d0
  do jko=1,nko
    do iko=1,nko
      rcoord(iko,jko)=sqrt(mass)*qcoord(iko,jko)
    enddo
  enddo
  return

end subroutine

subroutine density(ieig,nko,nbas,bas,wfu,qexp)

  implicit none
  
  integer, parameter :: iun=11

  integer,          intent(in) :: ieig
  integer,          intent(in) :: nko
  integer,          intent(in) :: nbas
  integer,          intent(in) :: bas(nko,nbas)
  double precision, intent(in) :: wfu(nbas)
  double precision, intent(in) :: qexp(nko)

  integer :: ix,iy,iz
  integer :: nn,n1,n2,n3
  integer :: nz,icnt
  integer :: iko,jko,kko,ibas
 
  double precision :: step(nko)
  double precision :: dr(nko)
  double precision :: dx(nko)
  double precision :: xq(nko)
  double precision :: q(nko),qq(nko)
  double precision :: dq(nko)

  double precision :: y,wt,hhh
  double precision :: dqqq,dxyz
  double precision :: dens,sum_dens

  character(len=18) :: cfile
  character(len=3)  :: cnum
  
  call make_steps(nko,step)
  write(cnum,'(I3)') ieig-1
  write(cfile,'("dens_state",A,".cube")') trim(adjustl(cnum))
  open(unit=iun,file=trim(cfile),status='REPLACE')
  call make_cube_header(iun,nko,step)
  ! Setup volume element for integration
  dx=step
  call dscal(nko,sqrt(xmass),dx,1)
  call dgemv('N',nko,nko,1.d0,rcoord,nko,dx,1,0.d0,xq,1)
  call vmult(nko,xq,xlam,dq)
  dqqq=1.d0
  dxyz=1.d0
  do ix=1,nko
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
        do iko=1,nko
          dx(iko)=isc(iko)*dr(iko)
          if(abs(dx(iko)).lt.1.d-9) dx(iko)=0.d0
        enddo
        call dscal(3,sqrt(xmass),dx,1)
        call dgemv('N',nko,nko,1.d0,rcoord,nko,dx,1,0.d0,xq,1)
        call vmult(3,xq,xlam,q)
        call eval_dens(nko,nbas,q,bas,wfu,y,dens)
        sum_dens=sum_dens+dens*dqqq
        ! check where in the cube we are by looking for zero's in the
        ! H-coordinates
        nz=count(abs(dr).gt.1.d-9) 
!       write(60,'(3F12.6,6F15.6,2E13.5,I5)') dr,xq,q,y,dens,nz
        select case (nz)
          case (0) ! 
            do iko=1,nko
              call psi_dens_dump_1D(ieig,nko,iko,dr,y*sqrt(dqqq)/sqrt(dxyz),dens*dqqq/dxyz)
            enddo
            do iko=1,nko-1
              do jko=iko+1,nko
                call psi_dens_dump_2D(ieig,nko,iko,jko,dr,y*sqrt(dqqq)/sqrt(dxyz),dens*dqqq/dxyz)
              enddo
            enddo
!           write(61,'(3F12.6,6F15.6,2E13.5,I5)') dr,xq,q,y,dens,nz
            dens0=dens
          case (1) ! on axis density
            do iko=1,nko
              if(abs(dr(iko)).gt.1.d-9) exit
            enddo 
            call psi_dens_dump_1D(ieig,nko,iko,dr,y*sqrt(dqqq)/sqrt(dxyz),dens*dqqq/dxyz)
            do jko=1,nko
              if(jko.eq.iko) cycle
              if(iko.lt.jko) then
                call psi_dens_dump_2D(ieig,nko,iko,jko,dr,y*sqrt(dqqq)/sqrt(dxyz),dens*dqqq/dxyz) 
              else
                call psi_dens_dump_2D(ieig,nko,jko,iko,dr,y*sqrt(dqqq)/sqrt(dxyz),dens*dqqq/dxyz) 
              endif
            enddo
          case (2) ! in plane
            iko=0
            jko=0
            do kko=1,nko
              if(abs(dr(kko)).gt.1.d-9) then
                if(iko.eq.0) then
                  iko=kko
                else
                  jko=kko
                endif
              endif
              if(iko*jko.gt.0) exit
            enddo 
            call psi_dens_dump_2D(ieig,nko,iko,jko,dr,y*sqrt(dqqq)/sqrt(dxyz),dens*dqqq/dxyz)
        end select
        ! always write to the cube-file
        icnt=icnt+1
        if(icnt.gt.6) then
          icnt=1
          if(nko.eq.3) write(iun,*)
        endif
        if(nko.eq.3) write(iun,'(ES17.10E2,1x)',advance='NO') dens*dqqq/dxyz
        if(nko.eq.3) call calc_inertia(dens*dqqq/dxyz,dr,T)
      enddo 
      icnt=0
      if(nko.eq.3) write(iun,*)
    enddo
  enddo
  write(6,'(/1x,"DENSITY DUMPED      INTEGRATED:",F10.4)') sum_dens
  write(6,'( 1x,"                     AT ORIGIN:",2F10.4)') dens0,dens0*dqqq/dxyz
  call eval_dens(nko,nbas,qexp,bas,wfu,y,densq)
  write(6,'( 1x,"                     AT EXPECT:",2F10.4)') densq,densq*dqqq/dxyz
  !
  write(6,'(/1x,"SHAPE ANALYSIS",/1x)')
  write(6,'(1x,"INERTIA TENSOR:",1x)',advance='NO')
  do iko=1,3
    do jko=1,3
      if(abs(t(jko,iko)).lt.1.d-12) t(jko,iko)=0.d0
      write(6,'(ES16.6)',advance='NO') t(jko,iko)
    enddo
    if(iko.lt.3) write(6,'(/1x,16x)',advance='NO')
  enddo
  write(6,*)
  call DIAG(3,3,T,Ie,Ck,0)                                          
  write(6,'(/1x,"   EIGENVALUES:",1x,3ES16.6)') ie
  write(6,'(/1x,"  EIGENVECTORS:",1x)',advance='NO')
  do iko=1,3
    do jko=1,3
      write(6,'(F16.10)',advance='NO') Ck(iko,jko)
    enddo
    if(iko.lt.3) write(6,'(/1x,16x)',advance='NO')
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

subroutine make_steps(nko,step)

  implicit none

  integer,          intent(in)  :: nko
  double precision, intent(out) :: step(nko)

  integer :: iko

  do iko=1,nko
    step(iko)=(cube(2,iko)-cube(1,iko))/(ngrid(iko)-1)
  enddo
  return

end subroutine

subroutine make_cube_header(iun,nko,step)

  implicit none

  integer,          intent(in)  :: iun
  integer,          intent(in)  :: nko
  double precision, intent(in)  :: step(nko)

  character(len=7) :: cnum

  integer :: iko,jko
  integer :: iat,ixyz

  write(iun,'("CUBE STYLE HEADER")')
  write(iun,'("OUTER LOOP: X, MIDDLE LOOP: Y, INNER LOOP: Z")')
  write(cnum,'(I7)') nat
  write(iun,'(A7,3F14.10)') adjustl(cnum),(cube(1,iko),iko=1,nko)
  do iko=1,nko
    write(cnum,'(I7)') ngrid(iko)
    write(iun,'(A7)',advance='NO') adjustl(cnum)
    do jko=1,nko
      if(jko.eq.iko) then
        write(iun,'(F14.10)',advance='NO') step(iko)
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

subroutine min_max_q_dens(nko,iko,qm,nbas,bas,wfu)

  implicit none
  
  double precision :: dq=0.01d0

  integer,          intent(in)  :: nko,iko,nbas
  integer,          intent(in)  :: bas(nko,nbas)
  double precision, intent(out) :: qm(2)  
  double precision, intent(in)  :: wfu(nbas)

  character(len=1), dimension(2) :: cmp=(/'-','+'/)

  integer :: is,ip,jp,jko,ibas
  integer :: n1,n2,n3

  double precision :: q(nko)
  double precision :: y,hhh,wt
  double precision :: dens,dmax,drel

  integer, save :: iun=10

  if(iko.eq.3) iun=iun+1
  q=0.d0
  write(6,'(1x,I3)',advance='NO') iko
  do is=1,2 ! -/+ direction
    q(iko)=(-1.d0)**(is+1)*dq
    dmax=-1.d0
    ip=0
    jp=0
    do
      ip=ip+1
      q(iko)=q(iko)+(-1.d0)**is*dq
      wt=0.d0
      do jko=1,nko
        wt=wt+q(jko)*q(jko)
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
      if(iko.eq.3) then
        write(iun,'(F10.6,3D15.6)') q(iko),y,dens,dmax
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
    qm(is)=q(iko)
    write(6,'(" Q",A1,":",F10.6," D:",2D15.6)',advance='NO') cmp(is),q(iko),dens,dmax
  enddo
  write(6,*)

end subroutine

subroutine psi_dens_dump_1D(ieig,nko,iko,dr,psi,dens)

  implicit none 

  integer, intent(in) :: ieig
  integer, intent(in) :: nko
  integer, intent(in) :: iko
  double precision, intent(in) :: dr(nko)
  double precision, intent(in) :: psi
  double precision, intent(in) :: dens

  logical :: lexist

  character(len=3)               :: cnum
  character(len=1), dimension(3) :: cxyz=(/'x','y','z'/)
  character(len=15)              :: cfile

  integer, save, dimension(3) :: init=(/0,0,0/)

  write(cnum,'(I3)') ieig-1
  write(cfile,'("dens_state",A,".",A1)') trim(adjustl(cnum)),cxyz(iko)
  inquire(file=trim(cfile),exist=lexist)
  if(lexist) then
    if(init(iko).eq.0) then
      init(iko)=1
      open(unit=12,file=trim(cfile),status='OLD')
      close(12,status='DELETE')
      open(unit=12,file=trim(cfile),status='NEW')
    else
      open(unit=12,file=trim(cfile),status='OLD',access='APPEND')
    endif
  else
    init(iko)=1
    open(unit=12,file=trim(cfile),status='NEW')
  endif
  write(12,'(F14.10,2F15.10,2ES20.10E2)') dr(iko),psi,dens,psi,dens
  close(12)

end subroutine

subroutine psi_dens_dump_2D(ieig,nko,iko,jko,dr,psi,dens)

  implicit none 

  integer, intent(in) :: ieig
  integer, intent(in) :: nko
  integer, intent(in) :: iko,jko
  double precision, intent(in) :: dr(nko)
  double precision, intent(in) :: psi
  double precision, intent(in) :: dens

  logical :: lexist

  character(len=3)               :: cnum
  character(len=1), dimension(3) :: cxyz=(/'x','y','z'/)
  character(len=16)              :: cfile

  integer, save, dimension(3,3)  :: init=RESHAPE((/1,0,0,0,1,0,0,0,1/),shape(init))

  write(cnum,'(I3)') ieig-1
  write(cfile,'("dens_state",A,".",A1,A1)') trim(adjustl(cnum)),cxyz(iko),cxyz(jko)
  inquire(file=trim(cfile),exist=lexist)
  if(lexist) then
    if(init(iko,jko).eq.0) then
      init(iko,jko)=1
      init(jko,iko)=1
      open(unit=12,file=trim(cfile),status='OLD')
      close(12,status='DELETE')
      open(unit=12,file=trim(cfile),status='NEW')
    else
      open(unit=12,file=trim(cfile),status='OLD',access='APPEND')
    endif
  else
    init(iko,jko)=1
    init(jko,iko)=1
    open(unit=12,file=trim(cfile),status='NEW')
  endif
  write(12,'(2F14.10,2F15.10,2ES17.10E2)') dr(iko),dr(jko),psi,dens,psi,dens
  close(12)

end subroutine

subroutine eval_dens(nk,nb,q,bas,wfu,y,dens)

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
        itop=1  ! PROLATE, USING Ir
!       write(6,'(/1x,"NEAR ",A7," TOP   x =",F10.6)') ctop(1),x
      case (+1)
        itop=3  ! OBLATE   USING IIIR
!       write(6,'(/1x,"NEAR ",A7," TOP   x =",F10.6)') ctop(2),x
    end select
  else
    itop=2      !          USING IIR
!   write(6,'(/1x,"STRONG ASYMMETRY  x =",F10.6)') x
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

end module
