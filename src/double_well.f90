module mod_double_well

  implicit none

  integer :: imag

  double precision :: qmin
  double precision :: Eoff

  integer                       :: nc1d
  double precision, allocatable :: cv1d(:)
  integer,          allocatable :: pot1d(:)
  

contains

subroutine double_well(nko,nc,cv,pot,om,ylam,qco)

  implicit none

  double precision, parameter :: facte=219474.63d0

  integer, intent(in) :: nko
  integer, intent(in) :: nc
  integer, intent(in) :: pot(nko,nc)

  double precision, intent(in) :: cv(nc)
  double precision, intent(in) :: om(nko)
  double precision, intent(in) :: ylam(nko)
  double precision, intent(in) :: qco(nko,nko)

  imag=maxloc(qco(:,minloc(om,1)),1)
  write(6,*) om*facte
  write(6,*) imag,minloc(om,1)
  call extract1d(nko,nc,cv,pot)
  call locate_min(nko,om,ylam,qco)
  stop

end subroutine double_well

subroutine extract1d(nko,nc,cv,pot)

  implicit none
 
  integer,          intent(in) :: nko,nc
  double precision, intent(in) :: cv(nc)
  integer,          intent(in) :: pot(nko,nc)

  integer :: ic,iko,isu

  ! extract 1D potential along imag-mode
  ! - count terms
  nc1d=0
  do ic=1,nc
    if(pot(imag,ic).eq.0) cycle
    isu=0
    do iko=1,nko
      if(iko.eq.imag) cycle
      isu=isu+pot(imag,ic)
    enddo
    if(isu.ne.0) cycle
    nc1d=nc1d+1
  enddo
  ! - allocate
  allocate(cv1d(nc1d))
  allocate(pot1d(nc1d))
  ! - extract
  nc1d=0
  do ic=1,nc
    if(pot(imag,ic).eq.0) cycle
    isu=0
    do iko=1,nko
      if(iko.eq.imag) cycle
      isu=isu+pot(imag,ic)
    enddo
    if(isu.ne.0) cycle
    nc1d=nc1d+1
    cv1d(nc1d)=cv(ic)
    pot1d(nc1d)=pot(imag,ic)
  enddo
  return

end subroutine extract1d

subroutine locate_min(nko,om,ylam,qco)

  implicit none

  double precision, parameter :: facte=219474.63d0
 
  integer,          intent(in) :: nko
  double precision, intent(in) :: om(nko)
  double precision, intent(in) :: ylam(nko)
  double precision, intent(in) :: qco(nko,nko)

  double precision :: dq,q,xq
  double precision :: En,Enr,Et,dEn
  double precision :: su

  integer :: ic
  integer :: it

  dq=0.1d0
  q=0.d0
  enr=0.d0
  it=0
  do while(dq.gt.1.d-7)
    it=it+1
    q=q+dq
    ! convert to cart coords
    xq=q*ylam(imag)*qco(imag,minloc(om,1))
    ! evaluate potential
    En=0.d0
    do ic=1,nc1d
      En=En+cv1d(ic)*xq**pot1d(ic)
    enddo
    ! is the first step already to big?
    if(it.eq.1.and.en.gt.0.d0) then
      q=q-dq
      dq=dq/10
      it=it-1
      cycle
    endif
    ! take at least 2 steps
    if(it.eq.1) cycle
    ! does the energy still decrease?
    if(En.gt.Enr) then
      write(6,'(7x,f14.7,3F15.3)') q,en*facte,enr*facte,dEn*facte
      q=q-dq
      dq=dq/10
      it=it-1
      cycle
    endif
    dEn=En-Enr
    Enr=En
    write(6,'(1x,i6,f14.7,3F15.3)') it,q,xq,en*facte,enr*facte,dEn*facte
    !
  enddo

end subroutine

end module mod_double_well
