subroutine setup_fbr_expectation(nD,ylam,qco,iprt,iopt)

  use mod_fbr_dat
  use mod_tools, only: timer

  implicit none

  integer, intent(in) :: nD
  double precision, intent(in) :: ylam(nD)
  double precision, intent(in) :: qco(nD,nD)
  integer, intent(in) :: iprt
  integer, intent(in) :: iopt

  integer :: iD
  integer :: mmpu(nD) ! store locally the intpoints for the Hamiltonian

  write(6,'(/1x,"==================")')
  write(6,'( 1x,"BUILDING OPERATORS")') 
  write(6,'( 1x,"==================")')
  call alloc_operators(nD,nbas,iprt,iopt)
  ! We can reduce the number of integration points for the operators since the 
  ! max polynomial will be significantly lower than for a typical potential
  ! and still retain accurate integrals!
  mmpu=mpu
  call reset_gauss()
  do iD=1,nD
    mpu(iD)=nint(0.5*(2*nfu(iD)+3))
    if(mod(mpu(iD),2).eq.0) mpu(iD)=mpu(iD)+1
  enddo
  write(6,'(/1x,"INTEGRATION PTS:",3I3)') mpu
  call make_gauss(nD,nfu,mpu,0)
  !
  call timer('Operators',-1)
  call build_operators_nD(nD,ylam,qco,mpu,HOn,XQn,XJn,nbas,bas,iopt)
  call timer('Operators',+1)
  if(iprt.eq.99.and.iopt.eq.0) call print_operators(nD,nbas)
  ! Reset the Gauss-Hermite stuff
  mpu=mmpu ! reset 
  call reset_gauss()
  call make_gauss(nD,nfu,mpu,0)
  return

end subroutine

subroutine alloc_operators(nD,nbas,iprt,iopt)

  use mod_memory
  use mod_exp_dat

  implicit none

  integer, intent(in) :: nD,nbas,iprt,iopt

  call malloc(qop,nbas,nbas,nD,"qOP")
  qop=0.d0
  call malloc(qexp,nD,"qexp")
  qexp=0.d0
  if(iopt.gt.0) return
  call malloc(q2op,nbas,nbas,nD,"q2OP")
  q2op=0.d0
  call malloc(q2exp,nD,"q2exp")
  q2exp=0.d0
  call malloc(xop,nbas,nbas,nD,"xOP")
  xop=0.d0
  call malloc(xexp,nD,"xexp")
  xexp=0.d0
  call malloc(x2op,nbas,nbas,nD,"x2OP")
  x2op=0.d0
  call malloc(x2exp,nD,"x2exp")
  x2exp=0.d0
  if(nD.eq.3) then
    call malloc(qqop,nbas,nbas,nD,"qqOP")
    qqop=0.d0
    call malloc(qqexp,nD,"qqexp")
    qqexp=0.d0
    call malloc(xyop,nbas,nbas,nD,"xyOP")
    xyop=0.d0
    call malloc(xyexp,nD,"xyexp")
    xyexp=0.d0
  endif
  if(iprt.ne.0) call mem_report("EXPECTATION")

end subroutine

subroutine build_operators_nd(nD,ylam,qco,mpu,HOn,XQn,XJn,nbas,bas,iopt)

  use mod_exp_dat
  use mod_fbr_dat, only: maxnfu,maxmpu

  implicit none

  integer,          intent(in)  :: nD
  double precision, intent(in)  :: ylam(nD)
  double precision, intent(in)  :: qco(nD,nD)
  integer,          intent(in)  :: mpu(maxmpu)
  double precision, intent(in)  :: HOn(maxnfu,maxmpu,3,nD)
  double precision, intent(in)  :: XQn(maxmpu,nD)
  double precision, intent(in)  :: XJn(maxmpu,nD)
  integer,          intent(in)  :: nbas
  integer,          intent(in)  :: bas(nbas,nD)
  integer,          intent(in)  :: iopt

  integer :: iD,jD,kD
  integer :: nstp,istp
  integer :: ig(nD)
  integer :: iend

  double precision :: qy(nD)
  double precision :: q(nD)
  double precision :: one(nD)
  double precision :: bra(nbas),ket(nbas)
  double precision :: xyz(nD)
  double precision :: wgt

  one=1.d0
  !
  ig=1
  do
    call gauss_int_gridp(nD,ig,XQn,one,q)
    call gauss_int_gridp(nD,ig,XQn,ylam,qy)
    call convert_q2xyz(nD,qco,qy,xyz)
    call gauss_int_setup_braket(nD,nbas,ig,bas,HOn,XJn,bra,ket,wgt)
    kD=0
    do iD=1,nD
      ! q-Operator
      call gauss_int_add_op(nbas,q(iD),bra,ket,qop(1,1,iD))
!     call dsyr('L',nbas,wgt*q(iD),ket,1,qop(1,1,iD),nbas)
      if(iopt.gt.0) cycle
      ! q^2-Operator
      call gauss_int_add_op(nbas,q(iD)*q(iD),bra,ket,q2op(1,1,iD))
!     call dsyr('L',nbas,wgt*q(iD)**2,ket,1,q2op(1,1,iD),nbas)
      ! x-Operator
      call gauss_int_add_op(nbas,xyz(iD),bra,ket,xop(1,1,iD))
!     call dsyr('L',nbas,wgt*xyz(iD),ket,1,xop(1,1,iD),nbas)
      ! x^2-Operator
      call gauss_int_add_op(nbas,xyz(iD)*xyz(iD),bra,ket,x2op(1,1,iD))
!     call dsyr('L',nbas,wgt*xyz(iD)**2,ket,1,x2op(1,1,iD),nbas)
      if(nD.lt.3) cycle
      do jD=iD+1,nD
        kD=kD+1
        ! qiqj-Operator
        call gauss_int_add_op(nbas,q(iD)*q(jD),bra,ket,qqop(1,1,kD))
!       call dsyr('L',nbas,wgt*q(iD)*q(jD),ket,1,qqop(1,1,iD),nbas)
        ! xy-Operator
        call gauss_int_add_op(nbas,xyz(iD)*xyz(jD),bra,ket,xyop(1,1,kD))
!       call dsyr('L',nbas,wgt*xyz(iD)*xyz(jD),ket,1,xyop(1,1,iD),nbas)
      enddo
    enddo
    call gauss_int_iterate(nD,ig,mpu,iend)
    if(iend.eq.nD) exit
  enddo
  ! Symmetrize
  kD=0
  do iD=1,nD
    call symmetrize_operator(nbas,qop(1,1,iD))
    if(iopt.gt.0) cycle
    call symmetrize_operator(nbas,q2op(1,1,iD))
    call symmetrize_operator(nbas,xop(1,1,iD))
    call symmetrize_operator(nbas,x2op(1,1,iD))
    if(nD.lt.3) cycle
    do jD=iD+1,nD
      kD=kD+1
      call symmetrize_operator(nbas,qqop(1,1,kD))
      call symmetrize_operator(nbas,xyop(1,1,kD))
    enddo
  enddo
  return

end subroutine

subroutine gauss_int_add_op(nb,op_val,bra,ket,fbr_op)

  implicit none

  integer, intent(in) :: nb
  double precision, intent(in)    :: op_val
  double precision, intent(in)    :: bra(nb)
  double precision, intent(in)    :: ket(nb)
  double precision, intent(inout) :: fbr_op(nb,nb) 

  integer :: ib,jb

  double precision :: y
 
  do ib=1,nb
    y=bra(ib)*op_val
    do jb=1,ib
      fbr_op(jb,ib)=fbr_op(jb,ib)+y*ket(jb)
    enddo
  enddo
  return

end subroutine

subroutine symmetrize_operator(nb,op)

  implicit none

  integer,          intent(in)    :: nb
  double precision, intent(inout) :: op(nb,nb) 

  integer :: ib,jb

  do ib=2,nb
    do jb=1,ib-1
      op(ib,jb)=op(jb,ib)
    enddo
  enddo

end subroutine

subroutine print_operators(nD,nbas)

  use mod_tools, only: matrix_print
  use mod_exp_dat

  implicit none

  integer, parameter :: nmax=20

  integer, intent(in) :: nD,nbas

  integer :: iD,jD,kD

  write(6,'(/1x,"Q-OPERATOR MATRIX")')
  do iD=1,nD
    write(6,'(/1x,"Coordinate  ",I1)') iD
    call matrix_print(nbas,min(nmax,nbas),qop(1,1,iD),1.d0)
  enddo
  write(6,'(//1x,"X-OPERATOR MATRIX")')
  do iD=1,nD
    write(6,'(/1x,"Coordinate  ",I1)') iD
    call matrix_print(nbas,min(nmax,nbas),xop(1,1,iD),1.d0)
  enddo
  write(6,'(//1x,"Q**2-OPERATOR MATRIX")')
  do iD=1,nD
    write(6,'(/1x,"Coordinate  ",I1)') iD
    call matrix_print(nbas,min(nmax,nbas),q2op(1,1,iD),1.d0)
  enddo
  write(6,'(//1x,"X**2-OPERATOR MATRIX")')
  do iD=1,nD
    write(6,'(/1x,"Coordinate  ",I1)') iD
    call matrix_print(nbas,min(nmax,nbas),x2op(1,1,iD),1.d0)
  enddo
  if(nD.lt.3) return
  write(6,'(//1x,"QiQj-OPERATOR MATRIX")')
  kD=0
  do iD=1,nD
    do jD=iD+1,nD
      kD=kD+1
      write(6,'(/1x,"Coordinates ","(",I1,",",I1,")")') iD,jD
      call matrix_print(nbas,min(nmax,nbas),qqop(1,1,kD),1.d0)
    enddo
  enddo
  write(6,'(//1x,"XY-OPERATOR MATRIX")')
  kD=0
  do iD=1,nD
    do jD=iD+1,nD
      kD=kD+1
      write(6,'(/1x,"Coordinates ","(",I1,",",I1,")")') iD,jD
      call matrix_print(nbas,min(nmax,nbas),xyop(1,1,kD),1.d0)
    enddo
  enddo
  return

end subroutine

subroutine eval_q_expect(nD,nbas,wfu)

  use mod_tools, only: matrix_print,vector_print
  use mod_exp_dat

  implicit none

  integer,          intent(in) :: nD
  integer,          intent(in) :: nbas
  double precision, intent(in) :: wfu(nbas)

  double precision :: su
  double precision :: ddot
  double precision :: tmp(nbas)

  integer :: iD
  integer :: ibas,jbas

  
  do iD=1,nD
!   write(6,'(/1x,"Wavefunction")') 
!   call vector_print(nbas,min(20,nbas),wfu,1.d0)
!   write(6,'(/1x,"Coordinate  ",I1)') iD
!   call matrix_print(nbas,min(20,nbas),qop(1,1,iD),1.d0)
    call dgemv('N',nbas,nbas,1.d0,qop(1,1,iD),nbas,wfu,1,0.d0,tmp,1)
!   write(6,'(/1x,"Halftransformed")') 
!   call vector_print(nbas,min(20,nbas),tmp,1.d0)
    qexp(iD)=ddot(nbas,wfu,1,tmp,1)
!   write(6,'(/1x,"Done:",F20.10)') qexp(iD)
  enddo

end subroutine

subroutine eval_q2_expect(nD,nbas,wfu)

  use mod_exp_dat

  implicit none

  integer,          intent(in) :: nD
  integer,          intent(in) :: nbas
  double precision, intent(in) :: wfu(nbas)

  double precision :: ddot
  double precision :: tmp(nbas)

  integer :: iD

  do iD=1,nD
    call dgemv('N',nbas,nbas,1.d0,q2op(1,1,iD),nbas,wfu,1,0.d0,tmp,1)
    q2exp(iD)=ddot(nbas,wfu,1,tmp,1)
  enddo

end subroutine

subroutine eval_qq_expect(nD,nbas,wfu)

  use mod_exp_dat

  implicit none

  integer,          intent(in) :: nD
  integer,          intent(in) :: nbas
  double precision, intent(in) :: wfu(nbas)

  double precision :: ddot
  double precision :: tmp(nbas)

  integer :: iD,jD
  integer :: ij

  ij=0
  do iD=1,nD-1
    do jD=iD+1,nD
      ij=ij+1
      call dgemv('N',nbas,nbas,1.d0,qqop(1,1,ij),nbas,wfu,1,0.d0,tmp,1)
      qqexp(ij)=ddot(nbas,wfu,1,tmp,1)
    enddo
  enddo

end subroutine

subroutine eval_x_expect(nD,nbas,wfu)

  use mod_exp_dat
  
  implicit none

  integer,          intent(in) :: nD
  integer,          intent(in) :: nbas
  double precision, intent(in) :: wfu(nbas)

  double precision :: su
  double precision :: ddot
  double precision :: tmp(nbas)

  integer :: iD
  integer :: ibas,jbas

  do iD=1,nD
    call dgemv('N',nbas,nbas,1.d0,xop(1,1,iD),nbas,wfu,1,0.d0,tmp,1)
    xexp(iD)=ddot(nbas,wfu,1,tmp,1)
  enddo

end subroutine

subroutine eval_x2_expect(nD,nbas,wfu)

  use mod_exp_dat

  implicit none

  integer,          intent(in) :: nD
  integer,          intent(in) :: nbas
  double precision, intent(in) :: wfu(nbas)

  double precision :: ddot
  double precision :: tmp(nbas)

  integer :: iD

  do iD=1,nD
    call dgemv('N',nbas,nbas,1.d0,x2op(1,1,iD),nbas,wfu,1,0.d0,tmp,1)
    x2exp(iD)=ddot(nbas,wfu,1,tmp,1)
  enddo

end subroutine

subroutine eval_xy_expect(nD,nbas,wfu)

  use mod_exp_dat

  implicit none

  integer,          intent(in) :: nD
  integer,          intent(in) :: nbas
  double precision, intent(in) :: wfu(nbas)

  double precision :: ddot
  double precision :: tmp(nbas)

  integer :: iD,jD
  integer :: ij

  ij=0
  do iD=1,nD-1
    do jD=iD+1,nD
      ij=ij+1
      call dgemv('N',nbas,nbas,1.d0,xyop(1,1,ij),nbas,wfu,1,0.d0,tmp,1)
      xyexp(ij)=ddot(nbas,wfu,1,tmp,1)
    enddo
  enddo

end subroutine

subroutine eval_expect_dvr(nD,ngi,ng,wfu)

  use mod_eig_dat,  only: grid_map
  use mod_grid_dat, only: xmin,dx,dtau
  use mod_exp_dat

  implicit none

  integer,          intent(in) :: nD,ng
  integer,          intent(in) :: ngi(nD)
  double precision, intent(in) :: wfu(ng)

  logical :: done

  integer :: iD,jD
  integer :: ij
  integer :: ig(3)
  integer :: idx

  double precision :: x,y,xy
  double precision :: den

  xexp=0.d0
  x2exp=0.d0
  if(nD.eq.3) xyexp=0.d0
  ig=1
  done=.false.
  do while(.not.done)
    idx=grid_map(ig(1),ig(2),ig(3))
    den = wfu(idx)*wfu(idx)
    ij=0
    do iD=1,nD
      x=xmin(iD)+(ig(iD)-1)*dx(iD)
      xexp(iD) = xexp(iD) + x*den*dtau
      x2exp(iD) = x2exp(iD) + x*x*den*dtau
      if(nD.lt.3) cycle
      do jD=iD+1,nD
        ij=ij+1
        y=xmin(jD)+(ig(jD)-1)*dx(jD)
        xy=x*y
        xyexp(ij) = xyexp(ij) + xy*den*dtau 
      enddo
    enddo
    call iterate_grid(nD,ig,ngi,done)
  enddo

end subroutine

subroutine build_q_var(nD,var)

  use mod_exp_dat

  implicit none

  integer,          intent(in)  :: nD
  double precision, intent(out) :: var(nD)

  integer :: iD,jD

  var=0.d0
  do iD=1,nD
    var(iD)=q2exp(iD)-qexp(iD)*qexp(iD)
  enddo

end subroutine

subroutine build_q_cov(nD,var,cov)

  use mod_exp_dat

  implicit none

  integer,          intent(in)  :: nD
  double precision, intent(in)  :: var(nD)
  double precision, intent(out) :: cov(nD,nD)

  integer :: iD,jD,kD,lD

  kD=0
  lD=0
  cov=0.d0
  do iD=1,nD
    do jD=1,nD
      if(iD-jD.lt.0) then
        kD=kD+1
        cov(iD,jD)=qqexp(kD)-qexp(iD)*qexp(jD)
      else if(iD-jD.gt.0) then
        lD=lD+1
        cov(iD,jD)=qqexp(lD)-qexp(iD)*qexp(jD)
      endif
      cov(jD,iD)=cov(iD,jD)
    enddo
  enddo

end subroutine

subroutine build_x_var(nD,var)

  use mod_exp_dat

  implicit none

  integer,          intent(in)  :: nD
  double precision, intent(out) :: var(nD)

  integer :: iD

  var=0.d0
  do iD=1,nD
    var(iD)=x2exp(iD)-xexp(iD)*xexp(iD)
  enddo

end subroutine

subroutine build_x_cov(nD,var,cov)

  use mod_exp_dat

  implicit none

  integer,          intent(in)  :: nD
  double precision, intent(in)  :: var(nD)
  double precision, intent(out) :: cov(nD,nD)

  integer :: iD,jD,kD,lD

  kD=0
  lD=0
  cov=0.d0
  do iD=1,nD
    do jD=1,nD
      if(iD-jD.lt.0) then
        kD=kD+1
        cov(iD,jD)=xyexp(kD)-xexp(iD)*xexp(jD)
      else if(iD-jD.gt.0) then
        lD=lD+1
        cov(iD,jD)=xyexp(lD)-xexp(iD)*xexp(jD)
      endif
      cov(jD,iD)=cov(iD,jD)
    enddo
  enddo

end subroutine

subroutine build_cor(nD,var,cov,cor)

  use mod_exp_dat

  implicit none

  integer,          intent(in)  :: nD
  double precision, intent(in)  :: var(nD)
  double precision, intent(out) :: cov(nD,nD)
  double precision, intent(out) :: cor(nD,nD)

  integer :: iD,jD

  do iD=1,nD
    cov(iD,iD)=var(iD)
  enddo
  cor=0.d0
  do iD=1,nD
    do jD=1,nD
      cor(iD,jD)=cov(iD,jD)/sqrt(var(iD)*var(jD))
    enddo
  enddo

end subroutine

subroutine print_expect(clab,nD,mD,expect)

  implicit none

  character(len=*), intent(in) :: clab
  integer,          intent(in) :: nD,mD
  double precision, intent(in) :: expect(nD*mD)

  integer :: i,ilen
  integer :: iD,jD,ij

  ilen=len(clab)
  write(6,'(1x)',advance='NO')
  do i=ilen+1,6
    write(6,'(1x)',advance='NO')
  enddo
  write(6,'(A,":")',advance='NO') clab
  ij=0
  do iD=1,mD
    do jD=1,nD
      ij=ij+1
      write(6,'(F10.6)',advance='NO') expect(ij)
    enddo
    write(6,*)
    if(iD.lt.mD) then
      write(6,'(1x)',advance='NO') 
      do i=1,max(7,ilen+1)
        write(6,'(1x)',advance='NO')
      enddo
    endif
  enddo
  return

end subroutine
