module mod_fitting

  implicit none

  double precision, PARAMETER ::  thr_chi_1D=1.d-12 
  double precision, PARAMETER :: thr_dchi_1D=1.d-13
  double precision, PARAMETER ::  thr_chi_2D=1.d-10
  double precision, PARAMETER :: thr_dchi_2D=1.d-11
  double precision, PARAMETER ::  thr_chi_3D=1.d-10
  double precision, PARAMETER :: thr_dchi_3D=1.d-11
  integer,          PARAMETER ::     maxit1D=30
  integer,          PARAMETER ::     maxit2D=25
  integer,          PARAMETER ::     maxit3D=20

contains

subroutine fit_pot_init(it,nc,sig,iconv)

  implicit none

  integer,          intent(out) :: it
  integer,          intent(out) :: nc
  integer,          intent(out) :: iconv
  double precision, intent(out) :: sig

  it=0
  nc=0
  iconv=0
  sig=0.d0
  return

end subroutine

subroutine fit_pot_1D(i,nko,np,coord,e,ef,w,sigr,dsig,chi,dchi,escale)

  use mod_nmode, only: maxnc1D,n1D,co1D,V1D,nc1D,ipot1D,coeff1D

  implicit none

  integer,                             intent(in)    :: i
  integer,                             intent(in)    :: nko,np
  double precision, dimension(nko,np), intent(in)    :: coord
  double precision, dimension(np),     intent(inout) :: e,ef,w
  double precision,                    intent(inout) :: sigr,dsig
  double precision,                    intent(inout) :: chi,dchi
  double precision,                    intent(in)    :: escale

  double precision, allocatable, dimension(:,:) :: f
  double precision :: sig

  integer :: a

  sigr=sigr/escale
  allocate(f(n1D(i),nc1D(i)))
  f=0.d0
  do a=1,n1D(i)
    e(a)=V1D(a,i)
    call fitfu_poly(nko,maxnc1D,nc1D(i),n1D(i),a,coord(1,co1D(a,i)),ipot1D(1,1,i),f)
  enddo
  call least_squares_fit(maxnc1D,nc1D(i),np,n1D(i),f,e,w,coeff1D(1,i),ef,sig)
  dsig=(sig-sigr)*escale
  chi=sig*sig
  dchi=(chi-sigr*sigr)
  sigr=sig*escale
  deallocate(f)
  return

end subroutine

subroutine fit_pot_2D(ij,nko,np,coord,e,ef,w,sigr,dsig,chi,dchi,escale)

  use mod_nmode, only: maxnc1D,n2D,V2D,co2D,nc2D,ipot2D,coeff2D

  implicit none

  integer,                             intent(in)    :: ij
  integer,                             intent(in)    :: nko,np
  double precision, dimension(nko,np), intent(in)    :: coord
  double precision, dimension(np),     intent(inout) :: e,ef,w
  double precision,                    intent(inout) :: sigr,dsig
  double precision,                    intent(inout) :: chi,dchi
  double precision,                    intent(in)    :: escale

  double precision, allocatable, dimension(:,:) :: f
  double precision :: sig

  integer :: ab

  sigr=sigr/escale
  allocate(f(n2D(ij),nc2D(ij)))
  f=0.d0
  do ab=1,n2D(ij)
    e(ab)=V2D(ab,ij)
    call fitfu_poly(nko,maxnc1D**2,nc2D(ij),n2D(ij),ab,coord(1,co2D(ab,ij)),ipot2D(1,1,ij),f)
  enddo
  call least_squares_fit(maxnc1D**2,nc2D(ij),np,n2D(ij),f,e,w,coeff2D(1,ij),ef,sig)
  dsig=(sig-sigr)*escale
  chi=sig*sig
  dchi=(chi-sigr*sigr)
  sigr=sig*escale
  deallocate(f)
  return

end subroutine

subroutine fit_pot_3D(ijk,nko,np,coord,e,ef,w,sigr,dsig,chi,dchi,escale)

  use mod_nmode, only: maxnc1D,n3D,V3D,co3D,nc3D,ipot3D,coeff3D

  implicit none

  integer,                             intent(in)    :: ijk
  integer,                             intent(in)    :: nko,np
  double precision, dimension(nko,np), intent(in)    :: coord
  double precision, dimension(np),     intent(inout) :: e,ef,w
  double precision,                    intent(inout) :: sigr,dsig
  double precision,                    intent(inout) :: chi,dchi
  double precision,                    intent(in)    :: escale

  double precision, allocatable, dimension(:,:) :: f
  double precision :: sig

  integer :: abc

  sigr=sigr/escale
  allocate(f(n3D(ijk),nc3D(ijk)))
  f=0.d0
  do abc=1,n3D(ijk)
    e(abc)=V3D(abc,ijk)
    call fitfu_poly(nko,maxnc1D**3,nc3D(ijk),n3D(ijk),abc,coord(1,co3D(abc,ijk)),ipot3D(1,1,ijk),f)
  enddo
  call least_squares_fit(maxnc1D**3,nc3D(ijk),np,n3D(ijk),f,e,w,coeff3D(1,ijk),ef,sig)
  dsig=(sig-sigr)*escale
  chi=sig*sig
  dchi=(chi-sigr*sigr)
  sigr=sig*escale
  deallocate(f)
  return

end subroutine

subroutine fitfu_poly(nko,nc,nci,np,ip,coord,ipot,f) 

  implicit none

  integer,          intent(in)    :: nko,nc,nci,np,ip
  double precision, intent(in)    :: coord(nko)
  integer,          intent(in)    :: ipot(nc,nko)
  double precision, intent(inout) :: f(np,nci)

  integer :: ic,iko

  double precision :: cc(nko)
  double precision :: prod

  
  do ic=1,nci
    do iko=1,nko
      if(coord(iko).eq.0.d0.and.ipot(ic,iko).eq.0) then
        cc(iko)=1.d0
      else
        cc(iko)=coord(iko)**ipot(ic,iko)
      endif
    enddo
    prod=cc(1)
    do iko=2,nko
      prod=prod*cc(iko)
    enddo
    f(ip,ic)=prod
  enddo
  return

end subroutine

subroutine least_squares_fit(nc,nci,np,npi,g,y,w,c,yf,sig)

  implicit none

  integer, intent(in) :: nc,nci,np,npi
  double precision,                     intent(out) :: sig
  double precision,      dimension(np), intent(in)  :: y,w
  double precision, dimension(npi,nci), intent(in)  :: g
  double precision,      dimension(nc), intent(out) :: c
  double precision,      dimension(np), intent(out) :: yf

  integer :: iko,ic,jc,kc,ip

  double precision :: s,so,uc
  double precision :: F(np,nc)
  double precision :: U(nc,nc)

  do ip=1,npi
    yf(ip)=y(ip)
    do ic=1,nci
      f(ip,ic)=g(ip,ic)
    enddo
  enddo
  do ic=1,nci
    do jc=1,ic
      so=0.d0
      do ip=1,npi
        so=so+f(ip,ic)**2*w(ip)
      enddo
      u(jc,ic)=0.d0
      s=0.d0
      do ip=1,npi
        S=s+f(ip,ic)*f(ip,jc)*w(ip)
      enddo
      if(jc.ne.ic) then
        do ip=1,npi
          f(ip,ic)=f(ip,ic)-s*f(ip,jc)
        enddo
        do kc=1,jc
          u(kc,ic)=u(kc,ic)-s*u(kc,jc)
        enddo
        cycle
      endif
      if(s.gt.so*1.d-6) s=1.d0/sqrt(s)
      u(ic,ic)=1.d0
      do ip=1,npi
        f(ip,ic)=f(ip,ic)*s
      enddo
      do kc=1,ic
        u(kc,ic)=u(kc,ic)*s
      enddo
    enddo
  enddo
  do ic=1,nci
    uc=0.d0
    c(ic)=0.d0
    do ip=1,npi
      uc=uc+yf(ip)*f(ip,ic)*w(ip)
    enddo
    do jc=1,ic
      c(jc)=c(jc)+uc*u(jc,ic)
    enddo
    do ip=1,npi
      yf(ip)=yf(ip)-f(ip,ic)*uc
    enddo
  enddo
  sig=0.d0
  do ip=1,npi
    sig=sig+yf(ip)**2*w(ip)
    yf(ip)=y(ip)-yf(ip)
  enddo
  sig=sqrt(sig/(npi-1))
  return

end subroutine

subroutine fit_chk_conv(nD,isurf,it,chi,dchi,iconv)

  use mod_nmode

  implicit none

  integer,          intent(in)    :: nD
  integer,          intent(in)    :: isurf
  integer,          intent(in)    :: it
  double precision, intent(in)    :: chi,dchi
  integer,          intent(inout) :: iconv

  integer          :: maxit

  double precision :: thr_chi,thr_dchi

  iconv=0
  if(it.eq.1) return
  call fit_load_thr(nd,thr_chi,thr_dchi,maxit)
  if(chi.lt.thr_chi)   iconv=1
  if(abs(dchi).lt.thr_dchi) iconv=2
  if(nD.eq.1.and.coeff1D(nc1D(isurf),isurf).lt.0.d0) iconv=0
  if(it.eq.maxit) iconv=3
  return

end subroutine

subroutine fit_load_thr(nD,thr_chi,thr_dchi,maxit)

  implicit none

  integer,          intent(in)  :: nD
  double precision, intent(out) :: thr_chi,thr_dchi
  integer,          intent(out) :: maxit

  select case(nD)
    case(1)
      thr_chi=thr_chi_1D
      thr_dchi=thr_dchi_1D
      maxit=maxit1D
    case(2)
      thr_chi=thr_chi_2D
      thr_dchi=thr_dchi_2D
      maxit=maxit2D
    case(3)
      thr_chi=thr_chi_3D
      thr_dchi=thr_dchi_3D
      maxit=maxit3D
  end select

end subroutine

subroutine fit_print_results(nD,nko,isurf,npi,np,nc,cv,ipot,ncm,koord,e,ef,w,sig_train,sig_test,escale,info)

  use mod_nmode, only: co1D,co2D,co3D  
 
  implicit none
 
  integer, intent(in) :: nD
  integer, intent(in) :: nko
  integer, intent(in) :: isurf
  integer, intent(in) :: npi,np
  integer, intent(in) :: nc,ncm
  integer, intent(in) :: ipot(ncm,nko)
  integer, intent(in) :: info
 
  double precision, dimension(ncm),    intent(in) :: cv
  double precision, dimension(nko,np), intent(in) :: koord
  double precision, dimension(np),     intent(in) :: e,ef,w
  double precision,                    intent(in) :: sig_train,sig_test
  double precision,                    intent(in) :: escale

  character(len=5), dimension(2) :: cstep=(/'TEST ','TRAIN'/)

  integer :: ic,jc,iko,iw,ip,jp,kp

  if(info.eq.0) return
  write(6,'(/1x,"FITTED POTENTIAL",//2x,"TERM",4x,"COEFF",7x,"  I  J  K",/1x,31("-"))')
  jc=0
  do ic=1,nc
!   if(abs(cv(ic)).lt.1.d-10) cycle
    jc=jc+1
    write(6,'(2x,I4,F16.12,3I3)') jc,cv(ic),(ipot(ic,iko),iko=1,nko)
  enddo
  write(6,*)
  !
  do iw=1,0,-1
    kp=0
    do ip=1,npi
      if(nint(w(ip)).ne.iw) cycle
      if(kp.eq.0) then
        if(iw.eq.1) then
          write(6,'(1X,"TRAIN STANDARD DEVIATION [A.U.] AND [CM-1]:",5X,F16.10,F12.4)') sig_train,sig_train*escale
        else
          write(6,'(1X,"TEST  STANDARD DEVIATION [A.U.] AND [CM-1]:",5X,F16.10,F12.4)') sig_test,sig_test*escale
        endif
        write(6,*)
      endif
      if(info.le.1) exit
      select case(nD)
        case(1)
          jp=co1D(ip,isurf)
        case(2)
          jp=co2D(ip,isurf)
        case(3)
          jp=co3D(ip,isurf)
      end select
      kp=kp+1
      write(6,'(1x,3I8,":")',advance='NO') kp,ip,jp
      write(6,'(3F10.6)',advance='NO') (koord(iko,jp),iko=1,nko)
      write(6,'(3f16.10,F12.4,1x,A)') e(ip),ef(ip),(e(ip)-ef(ip)),(e(ip)-ef(ip))*escale,cstep(nint(w(ip)+1))
    enddo
    write(6,*)
  enddo
  return

end subroutine

subroutine fit_print_final_results(nko,np,nc,cv,ipot,coord,e,ef,w,sig_all,sig_train,sig_test,escale,info)

  use mod_nmode,    only: nmode_eval_pot_nD
  use mod_sampling, only: sampling_eval_train_test_sig
 
  implicit none
 
  integer,                             intent(in)  :: nko,np,nc
  integer,                             intent(in)  :: info
  double precision, dimension(nc),     intent(in)  :: cv
  integer, dimension(nc,nko),          intent(in)  :: ipot
  double precision, dimension(nko,np), intent(in)  :: coord
  double precision, dimension(np),     intent(in)  :: e
  double precision, dimension(np),     intent(out) :: ef
  double precision, dimension(np),     intent(in)  :: w
  double precision,                    intent(in)  :: sig_all,sig_train,sig_test,escale

  character(len=5), dimension(2) :: cstep=(/'TEST ','TRAIN'/)

  integer :: npx
  integer :: ip,ic,jc,iko
  double precision :: sig_all_rel
  double precision :: sig_train_rel
  double precision :: sig_test_rel
  double precision, allocatable, dimension(:) :: wx

  call nmode_eval_pot_nD(nko,np,coord,e,ef,sig_all_rel,1)
  allocate(wx(np))
  wx=w
  npx = nint(sum(wx))
  call sampling_eval_train_test_sig(np,e,ef,wx,sig_train_rel,sig_test_rel,1)
  deallocate(wx)
  !
  write(6,'(/1x,"DATA USAGE",//1x,"PROVIDED:",I6,/1x,"    USED:",I6,/1x,"COVERAGE:",F6.2)') &
          np,npx,dble(npx)/dble(np)*100.d0
  !
  write(6,'(/1x,"FITTED POTENTIAL",//2x,"TERM",4x,"COEFF",7x,"  I  J  K",/1x,31("-"))')
  jc=0
  do ic=1,nc
!   if(abs(cv(ic)).lt.1.d-10) cycle
    jc=jc+1
    write(6,'(2x,I4,F16.12,3I3)') jc,cv(ic),(ipot(ic,iko),iko=1,nko)
  enddo
  write(6,*)
  !
  write(6,'(1X,"FULL  STANDARD DEVIATION [A.U.], [CM-1] AND RELATIVE [%]:",5X,F16.10,F12.4,F7.2)') &
          sig_all,sig_all*escale,sig_all_rel*100.d0
  write(6,'(1X,"TRAIN STANDARD DEVIATION [A.U.], [CM-1] AND RELATIVE [%]:",5X,F16.10,F12.4,F7.2)') &
          sig_train,sig_train*escale,sig_train_rel*100.d0
  write(6,'(1X,"TEST  STANDARD DEVIATION [A.U.], [CM-1] AND RELATIVE [%]:",5X,F16.10,F12.4,F7.2)') &
          sig_test,sig_test*escale,sig_test_rel*100.d0
  write(6,*)
  if(info.eq.0) return
  do ip=1,np
    write(6,'(1x,I8,":")',advance='NO') ip
    write(6,'(3F10.6)',advance='NO') (coord(iko,ip),iko=1,nko)
    write(6,'(3f16.10,F12.4,F10.2,1x,A)',advance='NO') e(ip),ef(ip),(e(ip)-ef(ip)),(e(ip)-ef(ip))*escale
    if(abs(e(ip)).gt.1.d-9) then
      if(((e(ip)-ef(ip))/e(ip)*100.d0).lt.1.d5) then
        write(6,'(F7.2)',advance='NO') (e(ip)-ef(ip))/e(ip)*100.d0
      else
        write(6,'(4x,"X",2x)',advance='NO')
      endif
    else
      write(6,'(4x,"-",2x)',advance='NO') 
    endif
    write(6,'(1x,A)') cstep(nint(w(ip)+1))
  enddo
  write(6,*)
  return

end subroutine

end module
