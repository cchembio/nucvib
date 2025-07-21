module mod_sampling

contains

subroutine sampling_1D_init(it,i,ii,max1d,npi,imin,ind)

  implicit none

  integer, intent(out) :: it
  integer, intent(in)  :: i
  integer, intent(out) :: ii
  integer, intent(in)  :: max1d,npi,imin
  integer, intent(out) :: ind(max1d)
  
  ii=ii+1
  write(6,'(/1x,"1D SURFACE - MODES:",I4,8x,"   I:",I4/)') i,ii
  it=0
  ind=0
  ind(1)=1
  ind(imin+1)=1
  ind(npi)=1
  return  

end subroutine sampling_1D_init

subroutine sampling_2D_init(it,i,j,ij,max1d,npi,npj,ind)

  implicit none

  integer, intent(out) :: it
  integer, intent(in)  :: i,j
  integer, intent(out) :: ij
  integer, intent(in)  :: max1d
  integer, intent(in)  :: npi
  integer, intent(in)  :: npj
  integer, intent(out) :: ind(max1d,2)

  ij=ij+1
  write(6,'(/1x,"2D SURFACE - MODES:",2I4,4x,"  IJ:",I4/)') i,j,ij
  it=0  
  ind=0
  ind(1,:)=1
  ind(npi,1)=1
  ind(npj,2)=1
  return  

end subroutine sampling_2D_init

subroutine sampling_3D_init(it,i,j,k,ijk,max1d,npi,npj,npk,ind)

  implicit none

  integer, intent(out) :: it
  integer, intent(in)  :: i,j,k
  integer, intent(out) :: ijk
  integer, intent(in)  :: max1d
  integer, intent(in)  :: npi
  integer, intent(in)  :: npj
  integer, intent(in)  :: npk
  integer, intent(out) :: ind(max1d,3)

  ijk=ijk+1  
  write(6,'(/1x,"3D SURFACE - MODES:",3I4," IJK:",I4/)') i,j,k,ijk
  it=0  
  ind=0
  ind(1,:)=1
  ind(npi,1)=1
  ind(npj,2)=1
  ind(npk,3)=1
  return  

end subroutine sampling_3D_init

subroutine sampling_1D_update(it,nko,np,max1d,idx,i,imin,npi1D,co1D,ind,w,wi,npi)

  implicit none

  integer,          intent(inout) :: it
  integer,          intent(in)    :: nko,np,max1D
  integer,          intent(in)    :: idx,i
  integer,          intent(in)    :: imin
  integer,          intent(in)    :: npi1D
  integer,          intent(in)    :: co1D(max1D,nko) 
  integer,          intent(out)   :: ind(max1D)
  double precision, intent(out)   :: w(np),wi(np)
  integer,          intent(out)   :: npi

  integer :: ip

  it=it+1
  if(it.gt.1) then
    ! add new points
    call sampling_1D_fill_max_gap(it,max1D,imin+1,imin,1,-1,ind)
    call sampling_1D_fill_max_gap(it,max1D,imin+1,imin+2,npi1D,1,ind)
  else
    ! restart
    wi=0.d0
  endif
  ! use index array to update weights
  npi=0
  do ip=1,npi1D
    if(ind(ip).eq.0) cycle
    npi=npi+1
    wi(ip)=1.d0
    w(co1d(ip,i))=1.d0
  enddo
  return

end subroutine sampling_1D_update

subroutine sampling_2D_update(it,nko,np,max1d,idx,jdx,ij, &
                              imin,jmin,npi1D,npj1D,co2D,ind2d,w,wi, &
                              npi,npj,npij)

  implicit none

  integer,          intent(inout) :: it
  integer,          intent(in)    :: nko,np,max1d
  integer,          intent(in)    :: idx,jdx,ij
  integer,          intent(in)    :: imin,jmin
  integer,          intent(in)    :: npi1D,npj1D
  integer,          intent(in)    :: co2d(max1d**2,nko*(nko-1)/2) 
  integer,          intent(out)   :: ind2d(max1d-1,2)
  double precision, intent(out)   :: w(np),wi(np)
  integer,          intent(out)   :: npi,npj,npij

  integer :: ip,ig,jg

  it=it+1
  if(it.gt.1) then
    ! add new points
    call sampling_1D_fill_max_gap(it,max1d-1,imin+1,imin,1,-1,ind2D(:,1))
    call sampling_1D_fill_max_gap(it,max1d-1,imin,imin+1,npi1D,1,ind2D(:,1))
    call sampling_1D_fill_max_gap(it,max1d-1,jmin+1,jmin,1,-1,ind2D(:,2))
    call sampling_1D_fill_max_gap(it,max1d-1,jmin,jmin+1,npj1D,1,ind2D(:,2))
  else
    ! restart
    wi=0.d0
    w=0.d0
  endif
  ! use index array to update weights
  ip=0
  do ig=1,npi1D
    do jg=1,npj1D
      ip=ip+1
      if(ind2d(ig,1).eq.0) cycle
      if(ind2d(jg,2).eq.0) cycle
      wi(ip)=1.d0
      w(co2d(ip,ij))=1.d0
    enddo
  enddo
  npi=count(ind2D(:,1).ne.0)
  npj=count(ind2D(:,2).ne.0)
  npij=count(wi(1:npi1D*npj1D).gt.1.d-9)
  return

end subroutine sampling_2D_update

subroutine sampling_3D_update(it,nko,np,max1d,idx,jdx,kdx,ijk, &
                              imin,jmin,kmin,npi1D,npj1D,npk1D,co3D,ind3d,w,wi, &
                              npi,npj,npk,npijk)

  implicit none

  integer,          intent(inout) :: it
  integer,          intent(in)    :: nko,np,max1d
  integer,          intent(in)    :: idx,jdx,kdx,ijk
  integer,          intent(in)    :: imin,jmin,kmin
  integer,          intent(in)    :: npi1D,npj1D,npk1D
  integer,          intent(in)    :: co3d(max1d**3,nko*(nko-1)*(nko-2)/6) 
  integer,          intent(out)   :: ind3d(max1d-1,3)
  double precision, intent(out)   :: w(np),wi(np)
  integer,          intent(out)   :: npi,npj,npk,npijk

  integer :: ip,ig,jg,kg

  it=it+1
  if(it.gt.1) then
    ! add new points
    call sampling_1D_fill_max_gap(it,max1d-1,imin+1,imin,1,-1,ind3D(:,1))
    call sampling_1D_fill_max_gap(it,max1d-1,imin,imin+1,npi1D,1,ind3D(:,1))
    call sampling_1D_fill_max_gap(it,max1d-1,jmin+1,jmin,1,-1,ind3D(:,2))
    call sampling_1D_fill_max_gap(it,max1d-1,jmin,jmin+1,npj1D,1,ind3D(:,2))
    call sampling_1D_fill_max_gap(it,max1d-1,kmin+1,kmin,1,-1,ind3D(:,3))
    call sampling_1D_fill_max_gap(it,max1d-1,kmin,kmin+1,npk1D,1,ind3D(:,3))
  else
    ! restart
    wi=0.d0
  endif
  ! use index array to update weights
  ip=0
  do ig=1,npi1D
    do jg=1,npj1D
      do kg=1,npk1D
        ip=ip+1
        if(ind3d(ig,1).eq.0) cycle
        if(ind3d(jg,2).eq.0) cycle
        if(ind3d(kg,3).eq.0) cycle
        wi(ip)=1.d0
        w(co3d(ip,ijk))=1.d0
      enddo
    enddo
  enddo
  npi=count(ind3D(:,1).ne.0)
  npj=count(ind3D(:,2).ne.0)
  npk=count(ind3D(:,3).ne.0)
  npijk=count(wi(1:npi1D*npj1D*npk1D).gt.1.d-9)
  return

end subroutine sampling_3D_update

subroutine sampling_1D_fill_max_gap(it,max1d,imin,ipa,ipe,istep,ind)

  implicit none

  integer, intent(in)    :: it
  integer, intent(in)    :: max1d
  integer, intent(in)    :: imin
  integer, intent(in)    :: ipa,ipe,istep
  integer, intent(inout) :: ind(max1d)

  integer :: ip,ipr
  integer :: dip,dipr
  integer :: jp

  ipr=imin
  jp=0 
  dipr=0
  do ip=ipa,ipe,istep
    ! skip until first included point from last iter
    if(ind(ip).eq.0) cycle
    ! how large is the gap?
    dip=abs(ip-ipr)-1
    ! skip consecutive points
    if(dip.eq.0) then
      ipr=ip
      cycle
    endif
    ! we find the largest gap
    ! using ".gt." ensures that we will grow from close to minimum first
    if(dip.gt.dipr) then
      jp=ipr+istep*nint(dip/2.d0)
      dipr=dip
    endif
    ! new "start" point for gap measurement
    ipr=ip
  enddo
  ! set new point to include
  if(jp.ne.0) ind(jp)=it
  return

end subroutine

subroutine sampling_iter_fit_print(mac,mic,np,nc,sig,dsig,chi,dchi,crit,iconv,info)

  implicit none

  integer, intent(in) :: mac,mic
  integer, intent(in) :: np,nc
  integer, intent(in) :: iconv,info

  double precision, intent(in) :: sig,dsig
  double precision, intent(in) :: chi,dchi
  double precision, intent(in) :: crit(2,2)
  
  integer :: i,ic

  if(mac.eq.1.and.mic.eq.1) then
    write(6,'(1x,1x,A3,1x,A3,5x,A2,3x,A2,2(1x,6x,A3,3x),5x,A7,3x,15x,4x,A7,7x,15x,/1x,117("-"))') &
         "MAC","MIC","NP","NC","SIG","DEL","MICCONV","MACCONV"
  endif
  write(6,'(1x,I4,I4,I7,I5,2F13.4,2ES15.5E2)',advance='NO') mac,mic,np,nc,sig,dsig,chi,dchi
  if(mac.ge.2.and.info.eq.1) then
    ic=max(1,abs(iconv))
    do i=1,mod(ic,2)+1
      write(6,'(F15.10)',advance='NO') crit(i,ic)
    enddo
    if(ic.eq.1) write(6,'(F10.6)',advance='NO') abs(crit(1,1)/crit(2,1)-1.d0)
  endif
  write(6,*) 

end subroutine

subroutine sampling_eval_train_test_sig(np,e,ef,w,sig_train,sig_test,imode)

  use mod_tools, only: vmult

  implicit none

  integer,          intent(in)    :: np,imode
  double precision, intent(in)    :: e(np)
  double precision, intent(in)    :: ef(np)
  double precision, intent(inout) :: w(np)
  double precision, intent(out)   :: sig_train,sig_test

  integer :: ip,npi_train,npi_test,izero
  double precision, allocatable :: tmp(:)
  double precision, allocatable :: de(:)
  double precision, allocatable :: den(:)

  allocate(tmp(np))
  allocate(de(np))
  allocate(den(np))
  de=e-ef
  den=1.d0
  if(imode.eq.1) den=e

  npi_train=count(w(1:np).gt.1.d-9)
  call vmult(np,de,w,tmp)
  izero=0
  sig_train=0.d0
  do ip=1,np
    if(tmp(ip).lt.1.d-12) cycle
    if(abs(den(ip)).lt.1.d-12) then
      izero=izero+1
      cycle
    endif
    sig_train = sig_train + (tmp(ip)/den(ip))**2
  enddo
  sig_train=sqrt(sig_train/dble(npi_train-1-izero))
  !
  w=1-w
  !
  npi_test=count(w(1:np).gt.1.d-9)
  call vmult(np,de,w,tmp)
  izero=0
  sig_test=0.d0 
  do ip=1,np
    if(tmp(ip).lt.1.d-12) cycle
    if(abs(den(ip)).lt.1.d-12) then
      izero=izero+1
      cycle
    endif
    sig_test = sig_test + (tmp(ip)/den(ip))**2
  enddo
  if(npi_test-1.gt.0) then
    sig_test=sqrt(sig_test/dble(npi_test-1-izero))
  else
    sig_test=-1.d0
  endif
  !
  w=1-w
  deallocate(tmp,de,den)
  return

end subroutine

end module mod_sampling
