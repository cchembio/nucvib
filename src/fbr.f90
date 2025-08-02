subroutine make_gauss(nD,nfu,mpu,iprt)

  use mod_vibctrl, only: ipot
  use mod_fbr_dat, only: maxnfu,maxmpu,HOn,XQn,XJn
  use mod_hermite, only: herpol
  use mod_memory
  use mod_pot_dat
  use mod_trust_region

  implicit none

  integer, intent(in) :: nD
  integer, intent(in) :: nfu(nD)
  integer, intent(in) :: mpu(nD)
  integer, intent(in) :: iprt

  integer :: iD,iP

  maxnfu=maxval(nfu(1:nD),1)
  maxmpu=maxval(mpu(1:nD),1)
  call malloc(HOn,maxnfu,maxmpu,3,nD,"HOn")
  HOn=0.d0
  call malloc(XQn,maxmpu,nD,"XQn")
  XQn=0.d0
  call malloc(XJn,maxmpu,nD,"XJn")
  if(iprt.ne.0) call mem_report('GAUSS')
  XJn=0.d0
  do iD=1,nD
    call herpol(mpu(iD),nfu(iD),HOn(1,1,1,iD),XQn(1,iD),XJn(1,iD),iprt)
  enddo
  if(ipot.eq.1.and.nD.gt.1) call convert_trust_region_q2n(nD,maxmpu,mpu,XQn)
  return

end subroutine

subroutine reset_gauss()

  use mod_fbr_dat

  implicit none

  deallocate(HOn)
  deallocate(XQn)
  deallocate(XJn)
  return

end subroutine

subroutine fbr_gauss_Hmat_nD(nD,om,ylam,qco,mpu,HOn,XQn,XJn, &
                             nn,bas,iprt)

  use mod_conversion, only:facte
  use mod_vibctrl, only: ipot,ipatch
  use mod_fbr_dat, only: maxnfu,maxmpu
  use mod_trust_region, only: nfit
  use mod_pes_patch

  implicit none

  integer,          intent(in)  :: nD
  double precision, intent(in)  :: om(nD)
  double precision, intent(in)  :: ylam(nD)
  double precision, intent(in)  :: qco(nD,nD)
  integer,          intent(in)  :: mpu(nD)
  double precision, intent(in)  :: HOn(maxnfu,maxmpu,3,nD)
  double precision, intent(in)  :: XQn(maxmpu,nD)
  double precision, intent(in)  :: XJn(maxmpu,nD)
  integer,          intent(in)  :: nn
  integer,          intent(in)  :: bas(nD,nn)
  integer,          intent(in)  :: iprt

  integer :: iD,jD,iP
  integer :: iend,icnt
  integer :: ig(nD),ig_line(nD)

  double precision :: V
  double precision :: plam(nD)
  double precision :: qy(nD)
  double precision :: xyz(nD)
  double precision :: bra(nn)
  double precision :: ket(nn)
  
  double precision, allocatable, dimension(:) :: V_line

  call convert_ylam2plam(nD,ylam,om,plam)
  !
  ig=1
  do  
    call gauss_int_gridp(nD,ig,XQn,ylam,qy)
    call convert_q2xyz(nD,qco,qy,xyz)
    if(ipot.eq.1) then
      call eval_pot_poly(nD,xyz,V)
    else
      do iD=1,nD
        qy(iD)=XQn(ig(iD),iD)
      enddo
      call potproc(nD,qy,V)
    endif
    ! Potential patch algorithm
    if(V.lt.0.d0.and.nD.ne.1.and.ipot.eq.1.and.ipatch.eq.1) then
      do iD = nD, 1, -1  ! we try all directios until we find one which can be patched
        ! Build the Potential along q_iD
        ig_line=ig
        if(allocated(V_line)) deallocate(V_line)
        allocate(V_line(mpu(iD)))
        do iP = 1, mpu(iD)
          ig_line(iD)=iP
          call gauss_int_gridp(nD,ig_line,XQn,ylam,qy)
          call convert_q2xyz(nD,qco,qy,xyz)
          call eval_pot_poly(nD,xyz,V_line(iP))
        enddo
        ! Check for the other coordinates if we are outside trust region
        ! Trust region for q_iD is checked inside patching subroutine
        icnt=0
        do jD = 1, nD
          if(jD.eq.iD) cycle
          if(ig(jD).lt.nfit(1,jD).or.ig(jD).gt.nfit(2,jD)) icnt=icnt+1
        enddo
        call patch_1D_potential(mpu(iD),XQn(1,iD),V_line,icnt,nfit(1,iD),nfit(2,iD))
        if(V_line(ig(iD)).gt.0.d0) then
          V=V_line(ig(iD))
          exit
        endif
      enddo
      if(V.lt.0.d0) then
        write(6,'(1x,"!!! ERROR !!! Unable to patch the potential.")')
        call exit(1) 
      endif
    endif
    call gauss_int_setup_braket(nD,nn,ig,bas,HOn,XJn,bra,ket)
    call gauss_int_add(nD,nn,ig,bas,bra,ket,plam,HOn,V,iprt)
    call gauss_int_iterate(nD,ig,mpu,iend)
    if(iend.eq.nD) exit
  enddo
  return

end subroutine

subroutine convert_ylam2plam(nD,ylam,om,plam)

  use mod_conversion, only: facte
  use mod_vibctrl, only: zero
  
  implicit none

  integer,          intent(in)  :: nD
  double precision, intent(in)  :: ylam(nD)
  double precision, intent(in)  :: om(nD)
  double precision, intent(out) :: plam(nD)

  integer :: iD
 
  do iD=1,nD
    if(abs(om(iD)).gt.zero) then
      plam(iD)=1.d0/ylam(iD)**2
    else
      plam(iD)=1.d0
    endif
  enddo
  return

end subroutine

subroutine gauss_int_gridp(nD,ig,xq,y,qy)

  use mod_fbr_dat, only: maxmpu

  implicit none

  integer,          intent(in)  :: nD
  integer,          intent(in)  :: ig(nD)
  double precision, intent(in)  :: XQ(maxmpu,nD)
  double precision, intent(in)  :: y(nD)
  double precision, intent(out) :: qy(nD)

  integer :: iD

  do iD=1,nD
    qy(iD) = xq(ig(iD),iD) * y(iD)
  enddo
  return

end subroutine

subroutine convert_q2xyz(nD,qco,q,co)

  implicit none

  integer, intent(in) :: nD
  
  double precision, intent(in)  :: qco(nD,nD)
  double precision, intent(in)  :: q(nD)
  double precision, intent(out) :: co(nD)

  integer :: iD,jD
  double precision :: su

  do iD=1,nD
    su = 0.d0
    do jD=1,nD
      su = su + qco(iD,jD)*q(jD)
    enddo
    co(iD) = su
  enddo
  return

end subroutine

subroutine gauss_int_setup_braket(nD,NN,ig,iv,HOn,XJn,bra,ket)

  use mod_fbr_dat, only: maxnfu,maxmpu

  implicit none

  integer, intent(in) :: nD
  integer, intent(in) :: NN
  integer, intent(in) :: ig(nD)
  integer, intent(in) :: iv(nD,NN)
  double precision, intent(in)  :: HOn(maxnfu,maxmpu,3,nD)
  double precision, intent(in)  :: XJn(maxmpu,nD)
  double precision, intent(out) :: bra(NN)
  double precision, intent(out) :: ket(NN)

  integer :: iD
  integer :: iB
  integer :: iop

  double precision :: wgt

  wgt = 1.d0
  do iD=1,nD
    wgt = wgt * XJn(ig(iD),iD)
  enddo
  iop=1
  do iB=1,NN
    ket(iB) = 1.d0
    do iD=1,nD
      ket(iB) = ket(iB) * HOn(iv(iD,iB),ig(iD),iop,iD)
    enddo
    bra(iB) = ket(iB) * wgt 
  enddo
  return

return

end subroutine

subroutine gauss_int_add(nD,nn,ig,bas,bra,ket,plam,HOn,V,iprt)

  use mod_fbr_dat, only: maxnfu,maxmpu 
  use mod_ham_dat
  
  implicit none

  integer, intent(in) :: nD
  integer, intent(in) :: NN
  integer, intent(in) :: ig(nD)
  integer, intent(in) :: bas(nD,NN)
  double precision, intent(in)  :: bra(NN)
  double precision, intent(in)  :: ket(NN)
  double precision, intent(in)  :: plam(nD)
  double precision, intent(in)  :: HOn(maxnfu,maxmpu,3,nD)
  double precision, intent(in)  :: V
  integer, intent(in) :: iprt

  integer :: ib,jb

  double precision :: Psq,Vx,H

  do ib=1,nn
    call gauss_int_kin_nD(nD,ig,bas(1,ib),HOn,plam,Psq)    
    Vx = V * ket(ib) 
    H = Psq + Vx
    do jb=1,ib
      hmat(jb,ib)=hmat(jb,ib)+bra(jb)*H
      hmat(ib,jb)=hmat(jb,ib)
!     if(iprt.lt.2) cycle
!     tmat(jb,ib)=tmat(jb,ib)+bra(jb)*Psq
!     tmat(ib,jb)=tmat(jb,ib)
!     vmat(jb,ib)=vmat(jb,ib)+bra(jb)*Vx 
!     vmat(ib,jb)=vmat(jb,ib)
    enddo
  enddo
  return

end subroutine

subroutine gauss_int_kin_nD(nD,ig,iv,HOn,plam,psq)

  use mod_fbr_dat, only: maxnfu,maxmpu

  implicit none 

  integer, intent(in) :: nD
  integer, intent(in) :: ig(nD)
  integer, intent(in) :: iv(nD)
  double precision, intent(in)  :: HOn(maxnfu,maxmpu,3,nD)
  double precision, intent(in)  :: plam(nD)
  double precision, intent(out) :: Psq

  integer :: iD,jD
  integer :: op(nD)

  double precision :: Psqi

  Psq=0.d0
  do iD=1,nD
    op=1
    op(iD)=3
    Psqi = -0.5d0*plam(iD)
    do jD=1,nD
      Psqi = Psqi * HOn(iv(jD),ig(jD),op(jD),jD)
    enddo
    Psq = Psq + Psqi
  enddo
  return

end subroutine

subroutine gauss_int_iterate(nD,ig,mp,iend)

  implicit none

  integer, intent(in)  :: nD
  integer, intent(out) :: ig(nD)
  integer, intent(in)  :: mp(nD)
  integer, intent(out) :: iend

  integer :: iD

  iend=0
  do iD=nD,1,-1
    ig(iD) = ig(iD) + 1
    if(ig(iD).gt.mp(iD)) then
      ig(iD) = 1
      iend=iend+1
    else
      exit
    endif
  enddo
  return

end subroutine


