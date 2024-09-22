SUBROUTINE autobasis(nd,nc,c,p,mp,w,y,q,m,nf,np,its,conv)

  use mod_hermite
  use mod_basis
  use mod_matrix
  use mod_conversion

  implicit none

  character(len=2) :: cnum

  integer,          intent(in)    :: nd,nc,its
  double precision, intent(in)    :: c(nc)
  integer,          intent(in)    :: p(nd,nc)
  integer,          intent(in)    :: mp(nd)
  double precision, intent(in)    :: w(nd)
  double precision, intent(in)    :: y(nd)
  double precision, intent(in)    :: q(nd,nd)
  double precision, intent(in)    :: m
  integer,          intent(inout) :: nf(nd)
  integer,          intent(inout) :: np(nd)
  double precision, intent(in)    :: conv

  integer :: ic
  integer :: id,jd
  integer :: nci,ici
  integer :: nfi,npi
  integer :: ieig
  integer, allocatable :: ip(:,:)

  double precision, dimension(its) :: evr,de
  double precision :: thr_conv

  double precision, allocatable :: ci(:)
  double precision :: wi(1)
  double precision :: yi(1)
  double precision :: qi(1,1)


  write(6,'(/1x,"AUTOMATIC BASIS SET CONSTRUCTION REQUESTED")')
  write(6,'(/1x,"TARGET STATE:")',advance='NO')
  select case (its)
    case(1)
      write(6,'(" GROUND STATE")')
    case(2)
      write(6,'(" FUNDAMENTAL ")')
    case default
      write(cnum,'(I2)') its-2
      write(6,'(1x,A,". OVERTONE")') trim(adjustl(cnum))
  end select
  thr_conv=10.d0**(-conv)
  write(6,'(1x," CONVERGENCE:",F8.2)') thr_conv
  write(6,'(/1x,"MODE"," NFU"," MPU","      EV  ","      EVR ","    CONV  ")') 
  do id=1,nd
    nci=0
    cloop1: do ic=1,nc
      do jd=1,nd
        if(jd.eq.id) cycle
        if(p(jd,ic).ne.0) cycle cloop1
      enddo
      nci=nci+1
    enddo cloop1
    allocate(ci(nci),ip(1,nci))
    ici=0
    cloop2: do ic=1,nc
      do jd=1,nd
        if(jd.eq.id) cycle
        if(p(jd,ic).ne.0) cycle cloop2
      enddo
      ici=ici+1
      ci(ici)=c(ic)
      ip(1,ici)=p(id,ic)
    enddo cloop2
    wi(1)=w(id)
    yi(1)=y(id)
    qi(1,1)=1.d0/dsqrt(m)
    !
    nfi=its+1-2
    de=10*thr_conv
    evr=0
    do while(de(its).gt.thr_conv)
      nfi=nfi+2
      npi=0.5*(2*nfi+mp(id))+1 
      nbas=nfi+1
      allocate(bas(1,nbas))
      call build_basis1D(nfi)
      allocate(H1(npi,nfi+1,3),XQ1(npi),XJ1(npi))
      call herpol(npi,nfi+1,H1,XQ1,XJ1,0)
      allocate(Hmat(nbas,nbas))
      allocate(Tmat(nbas,nbas))
      allocate(Vmat(nbas,nbas))
      call matrel1d(1,wi,yi,qi,nci,ci,ip,&
                    nfi+1,npi, &
                    h1,xq1,xj1, &
                    nbas,bas,0)
      allocate(xk(nbas,nbas))
      allocate(ev(nbas))
      call DIAG(nbas,nbas,hmat,ev,xk,0)
      ev=ev*facte
      do ieig=1,its
        de(ieig)=abs(ev(ieig)-evr(ieig))
      enddo
      deallocate(bas,h1,xq1,xj1,hmat,tmat,vmat,xk)
      if(de(its).gt.thr_conv) then
        evr(1:its)=ev(1:its)
        deallocate(ev)
      endif
    enddo
    do ieig=1,its
      if(ieig.eq.1) then
        write(6,'(1x,3I4,2F10.2,F10.4)') id,nfi,npi,ev(ieig),evr(ieig),de(ieig)
      else
        write(6,'(1x,12x,2F10.2,F10.4)') ev(ieig),evr(ieig),de(ieig)
      endif
    enddo
    nf(id)=nfi
    np(id)=npi
    deallocate(ev,ci,ip)
  enddo 
  nf(1)=-nf(1)

END SUBROUTINE
