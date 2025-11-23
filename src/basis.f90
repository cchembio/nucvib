subroutine read_fbr_basis_parameters(nD,mpot)

  use mod_vibctrl, only: its,conv,lisotrop
  use mod_fbr_dat

  implicit none

  character(len=2) :: cnum
  character(len=9) :: ioform

  integer,                intent(in)  :: nD
  integer, dimension(nD), intent(in)  :: mpot

  integer :: mD,iD
  double precision, allocatable :: dat(:)

  allocate(nfu(nD))
  allocate(mpu(nD))
  allocate(nmscale(nD))
  mD = 2*nD+2
  allocate(dat(mD))
  write(cnum,'(I2)') mD
  write(ioform,'("(",A,"F10.8",")")') trim(adjustl(cnum))
  read(5,ioform) dat
  lisotrop=.false.
  nfu(1:nD)=dat(1:nD)
  if(nD.gt.1.and.abs(dat(1)).lt.1.d0.and.abs(dat(1)).gt.1.d-9) then
    lisotrop=.true.
    do iD=1,nD
      nfu(iD)=sign(1.d0,dat(iD))*100.d0*abs(dat(1))
    enddo
  endif
  do iD=1,nD
    mpu(iD)=dat(nD+iD)+0.1d0
    if(mpu(iD).eq.0) mpu(iD)=0.5*(2*abs(nfu(iD))+mpot(iD))+1
  enddo
  its=nint(dat(2*nD+1))
  conv=nint(dat(2*nD+2))
  read(5,*) nmscale
  return

end subroutine

subroutine isotropic_basis(nD,mass,om,ylam,qco)

  use mod_tools,    only: phase_convention

  implicit none
  
  integer,                            intent(in)  :: nD
  double precision,                   intent(in)  :: mass
  double precision, dimension(nD),    intent(out) :: om,ylam
  double precision, dimension(nD,nD), intent(out) :: qco

  double precision, allocatable, dimension(:,:) :: hess
  double precision, allocatable, dimension(:,:) :: qco_iso
  double precision :: val
  
  write(6,'(/1x,"===========================")') nD
  write(6,'( 1x,i1,"D ISOTROPIC HARMONIC BASIS")') nD
  write(6,'( 1x,"===========================")')
  read(5,*) val
  allocate(hess(nD,nD))
  allocate(qco_iso(nD,nD))
  call isotropic_hessian(nD,hess,val)
  call weigh_matrix(nD,hess,mass,-1.d0)
  call diagonalize(nD,hess,nD,ylam,qco_iso,1)                                          
  ! Note that qco is unchanged, since we want the istropic oscillator
  ! axis to align with the original normal mode axis in the lab frame
  ! for potentials with vanishing gradients and 2nd order 2D coupling 
  ! both axis coincide anyway
  call weigh_matrix(nD,qco,mass,0.5d0)
  call frequencies(nD,om,ylam,qco)
  call weigh_matrix(nD,qco,mass,-0.5d0)
  deallocate(hess,qco_iso)
  return

end subroutine

subroutine build_fbr_basis(nD)

  use mod_fbr_dat

  implicit none

  integer, intent(in) :: nD

  select case(nD)
    case(1)
      nbas=nfu(1)+1
      allocate(bas(nD,nbas))
      call build_basis1D(nD,nbas,nfu(1),bas)
    case(2)
      call count_basis2D(nfu(1),nfu(2),nbas)
      allocate(bas(nD,nbas))
      call build_basis2D(nD,nbas,nfu(1),nfu(2),bas)
    case(3)
      call count_basis3D(nfu(1),nfu(2),nfu(3),nbas)
      allocate(bas(nD,nbas))
      call build_basis3D(nD,nbas,nfu(1),nfu(2),nfu(3),bas)
  end select
  return

end subroutine

subroutine print_fbr_basis(nD,iprt,efakt)

  use mod_harm_dat
  use mod_fbr_dat
  use mod_pot_dat, only: Eref

  implicit none

  integer,          intent(in) :: nD,iprt
  double precision, intent(in) :: efakt

  integer :: ibas,iD

  double precision :: eharm,om_old

  if(any(abs(nmscale-1.d0).gt.1.d-10)) then
    write(6,'(/1x,"HARMONIC SCALING FACTORS"/)')
    do iD = 1, nD
      om_old = om(iD)
      om(iD) = om(iD)*nmscale(iD)
      ylam(iD) = 1.d0/sqrt(abs(om(id)))
      write(6,'(1x,I2,3F10.3)') iD,nmscale(iD),om_old*efakt,om(iD)*efakt
    enddo
  endif
  write(6,'(/1x,"BASIS PER COORD:",3I3)') abs(nfu)
  if(nfu(1).lt.0) then
    nfu(1)=abs(nfu(1))
    write(6,'(/1x,"NORM PRUNED BASIS")') 
  endif
  write(6,'(/1x,"TOTAL NUMBER:   ",I9)') nbas
  if(iprt.ge.1) then
    write(6,*)
    do ibas=1,nbas
      write(6,'(1x,I5,":",3I3)',advance='NO') ibas,(bas(iD,ibas)-1,iD=1,nD)
      eharm = 0.d0
      do iD=1,nD
        eharm = eharm + (dble(bas(iD,ibas)-1)+0.5d0)*om(iD)
      enddo
      write(6,'(1x,F10.2)') (abs(eharm)+Eref)*efakt
    enddo
  endif
  nfu=nfu+1
  write(6,'(/1x,"INTEGRATION PTS:",3I3)') mpu
  return

end subroutine

subroutine build_basis1D(nD,nbas,nf1,bas)
 
  implicit none

  integer, intent(in)  :: nD  
  integer, intent(in)  :: nbas
  integer, intent(in)  :: nf1 
  integer, intent(out) :: bas(nD,nbas)

  integer :: nn
  integer :: n1,i1
  integer :: ib1

  nn=0
  do i1=0,abs(nf1)
    nn=nn+1
    bas(1,nn)=i1+1
  enddo
  return

end subroutine

subroutine count_basis2D(nf1,nf2,nbas)
 
  implicit none

  integer, intent(in)  :: nf1,nf2 
  integer, intent(out) :: nbas 

  integer :: nn
  integer :: n1,i1,n2,i2
  integer :: n12

  nn=0
  if(nf1.gt.0) then
    do i1=0,nf1
      do i2=0,nf2
        nn=nn+1
      enddo
    enddo
  else
    n1=abs(nf1)
    n2=nf2
    n12=n1*n2
    do i1=0,n1
      do i2=0,n2
        if((i1*n2+i2*n1).gt.n12) cycle
        nn=nn+1
      enddo
    enddo
  endif
  nbas=nn
  return

end subroutine

subroutine build_basis2D(nD,nbas,nf1,nf2,bas)
 
  implicit none

  integer, intent(in)  :: nD      
  integer, intent(in)  :: nbas    
  integer, intent(in)  :: nf1,nf2 
  integer, intent(out) :: bas(nD,nbas)

  integer :: nn
  integer :: n1,i1,n2,i2
  integer :: n12

  nn=0
  if(nf1.gt.0) then
    do i1=0,nf1
      do i2=0,nf2
        nn=nn+1
        bas(1,nn)=i1+1
        bas(2,nn)=i2+1
      enddo
    enddo
  else
    n1=abs(nf1)
    n2=nf2
    n12=n1*n2
    do i1=0,n1
      do i2=0,n2
        if(i1*n2+i2*n1.gt.n12) cycle
        nn=nn+1
        bas(1,nn)=i1+1
        bas(2,nn)=i2+1
      enddo
    enddo
  endif
  return

end subroutine

subroutine count_basis3D(nf1,nf2,nf3,nbas)
 
  implicit none

  integer, intent(in)  :: nf1,nf2,nf3
  integer, intent(out) :: nbas       

  integer :: nn
  integer :: n1,i1,n2,i2,n3,i3
  integer :: n12,n13,n23,n123

  nn=0
  if(nf1.gt.0) then
    do i1=0,nf1
      do i2=0,nf2
        do i3=0,nf3
          nn=nn+1
        enddo
      enddo
    enddo
  else
    n1=abs(nf1)
    n2=nf2
    n3=nf3
    n123=n1*n2*n3
    n12=n1*n2
    n13=n1*n3
    n23=n2*n3
    do i1=0,n1
      do i2=0,n2
        do i3=0,n3
          if(i1*n23+i2*n13+i3*n12.gt.n123) cycle
          nn=nn+1
        enddo
      enddo
    enddo
  endif
  nbas=nn
  return

end subroutine

subroutine build_basis3D(nD,nbas,nf1,nf2,nf3,bas)
 
  implicit none

  integer, intent(in)  :: nD
  integer, intent(in)  :: nbas
  integer, intent(in)  :: nf1,nf2,nf3
  integer, intent(out) :: bas(nD,nbas)

  integer :: nn
  integer :: n1,i1,n2,i2,n3,i3
  integer :: n12,n13,n23,n123

  nn=0
  if(nf1.gt.0) then
    do i1=0,nf1
      do i2=0,nf2
        do i3=0,nf3
          nn=nn+1
          bas(1,nn)=i1+1
          bas(2,nn)=i2+1
          bas(3,nn)=i3+1
        enddo
      enddo
    enddo
  else
    n1=abs(nf1)
    n2=nf2
    n3=nf3
    n123=n1*n2*n3
    n12=n1*n2
    n13=n1*n3
    n23=n2*n3
    do i1=0,n1
      do i2=0,n2
        do i3=0,n3
          if(i1*n23+i2*n13+i3*n12.gt.n123) cycle
          nn=nn+1
          bas(1,nn)=i1+1
          bas(2,nn)=i2+1
          bas(3,nn)=i3+1
        enddo
      enddo
    enddo
  endif
  return

end subroutine

SUBROUTINE autobasis(nD,nc,c,p,mpot,w,y,q,its,conv,efakt,iprt)

  ! TODO: CORRECT MODULES!!!
  use mod_fbr_dat
  use mod_eig_dat
  use mod_ham_dat
  use mod_pot_dat, only: sym

  implicit none

  integer, parameter :: itmax=20

  integer,          intent(in) :: nd,nc
  double precision, intent(in) :: c(nc)
  integer,          intent(in) :: p(nd,nc)
  integer,          intent(in) :: mpot(nd)
  double precision, intent(in) :: w(nd)
  double precision, intent(in) :: y(nd)
  double precision, intent(in) :: q(nd,nd)
  integer,          intent(in) :: its
  integer,          intent(in) :: conv
  double precision, intent(in) :: efakt
  integer,          intent(in) :: iprt

  integer :: i
  integer :: id
  integer :: iter,nfi,mpi
  integer :: ieig
  integer :: iconv
  integer :: nfu_opt(nD)
  integer :: mpu_opt(nD)

  double precision, dimension(its) :: evr,de
  double precision :: thr_conv

  double precision :: wi(1)
  double precision :: yi(1)
  double precision :: qi(1,1)
  
  integer :: nci,ici
  integer,          allocatable :: ip(:,:)
  double precision, allocatable :: ci(:)

  if(its.eq.0) return
  call autosolve_head(1,its,conv,thr_conv)
  wi=0.d0
  yi=0.d0
  qi=0.d0
  nfu_opt=0
  mpu_opt=0
  do id=1,nd
    call autosolve_1Dpot_count(nD,iD,nci)
    allocate(ci(nci),ip(1,nci))
    call autosolve_1Dpot_extract(nD,iD,nci)
    call autobasis_iter_start(nD,w,y,q,its,thr_conv,id,wi(1),yi(1),qi(1,1),iter,nfi,de,evr)
    do 
      call autobasis_iter_step(nD,iD,sym(iD),iter,nfi,nfu_opt,mpi,mpu_opt,mpot(id),nbas)
      allocate(bas(1,nbas))
      call build_basis1D(1,nbas,nfi,bas)
      call init_hamiltonian(nbas,0,0)
      call make_gauss(1,nbas,mpi,0)
      call fbr_gauss_Hmat_nD(1,wi(1),yi(1),qi(1,1),mpi,HOn,XQn,XJn,nbas,bas,0)
      call init_eigval(nbas,its,0)
      call diagonalize(nbas,Hmat,its,ev,xk,1)
      call autosolve_convergence(its,thr_conv,efakt,nbas,ev,de,evr,iconv)
      deallocate(bas)
      call reset_gauss()
      call reset_hamiltonian()
      if(iconv.eq.1) exit
      if(iter.eq.itmax) exit
      call reset_eigval()
      flush(6)
    enddo
    call autobasis_mode_results(id,sym(id),its,iter,nfu_opt(iD),mpu_opt(iD),ev,evr,de,iprt)
    call reset_eigval()
    deallocate(ci,ip)
  enddo 
  call pop_potential(nD)
  nfu=nfu_opt
  nfu(1)=-nfu(1)
  mpu=mpu_opt
  return

END SUBROUTINE

subroutine autosolve_head(imethod,its,conv,thr_conv)

  implicit none

  integer,           intent(in) :: imethod
  integer,           intent(in) :: its
  integer,           intent(in) :: conv
  double precision, intent(out) :: thr_conv

  character(len=2) :: cnum

  character(len=9), dimension(3) :: cauto=(/'BASIS SET','GRID     ','GRID     '/)

  write(6,'(/1x,"===============================")',advance='NO')
  if(imethod.eq.1) then
    write(6,'("=====")')
  else
    write(6,*)
  endif
  write(6,'( 1x,"AUTOMATIC ",A," CONSTRUCTION")') trim(cauto(imethod))
  write(6,'( 1x,"===============================")',advance='NO')
  if(imethod.eq.1) then
    write(6,'("=====")')
  else
    write(6,*)
  endif
  ! initialize some stuff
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
  return

end subroutine

subroutine autosolve_1Dpot_count(nd,id,nci)

  use mod_pot_dat

  implicit none

  integer, intent(in)  :: nd
  integer, intent(in)  :: id
  integer, intent(out) :: nci

  integer :: ic,jd

  nci=0
  if(id.gt.1) call pop_potential(nD)
  cloop: do ic=1,nc
    do jd=1,nd
      if(jd.eq.id) cycle
      if(pot(jd,ic).ne.0) cycle cloop
    enddo
    nci=nci+1
    sym(iD)=max(sym(iD),mod(pot(id,ic),2))
  enddo cloop
  return

end subroutine

subroutine autosolve_1Dpot_extract(nd,id,nci)

  use mod_pot_dat

  implicit none

  integer,          intent(in)    :: nd
  integer,          intent(in)    :: id
  integer,          intent(in)    :: nci

  integer :: ici,ic,jd

  double precision :: ci(nci)
  double precision :: ip(nci)

  ici=0
  cloop: do ic=1,nc
    do jd=1,nd
      if(jd.eq.id) cycle
      if(pot(jd,ic).ne.0) cycle cloop
    enddo
    ici=ici+1
    ci(ici)=cv(ic)
    ip(ici)=pot(id,ic)
  enddo cloop
  !
  call stash_potential(nD)
  allocate(cv(nci))
  allocate(pot(nD,nci))
  pot=0
  do ici=1,nci
    cv(ici)=ci(ici)
    pot(1,ici)=ip(ici)
  enddo
  nc=nci
  return

end subroutine

subroutine autobasis_iter_start(nd,w,y,q,its,thr_conv,id,wi,yi,qi,iter,nf,de,evr)

  implicit none

  integer,          intent(in)    :: nd
  double precision, intent(in)    :: w(nd)
  double precision, intent(in)    :: y(nd)
  double precision, intent(in)    :: q(nd,nd)
  integer,          intent(in)    :: its
  double precision, intent(in)    :: thr_conv
  integer,          intent(in)    :: id
  double precision, intent(inout) :: wi,yi,qi
  integer,          intent(inout) :: iter
  integer,          intent(inout) :: nf
  double precision, intent(inout) :: de(its)
  double precision, intent(inout) :: evr(its)

  wi=w(id)
  yi=y(id)
  qi=maxval(q(:,id),1)
  iter=0
  nf=its+1-1
  de=10*thr_conv
  evr=0.d0
  return

end subroutine

subroutine autobasis_iter_step(nD,iD,isym,iter,nfi,nfu,mpi,mpu,mpot,nbas)

  implicit none

  integer, intent(in)  :: nD,iD
  integer, intent(in)  :: isym
  integer, intent(in)  :: mpot
  integer, intent(inout) :: iter
  integer, intent(inout) :: nfi,nfu(nD)
  integer, intent(inout) :: mpi,mpu(nD)
  integer, intent(inout) :: nbas

  iter=iter+1
  nfi=nfi+1+(1-isym)
  nfu(iD)=nfi
  mpi=nint(0.5*(2*nfi+mpot+1))
  if(mod(mpi,2).eq.0) mpi=mpi+1 
  mpu(iD)=mpi
  nbas=nfi+1
  return

end subroutine

subroutine autosolve_convergence(its,thr,ef,nb,ev,de,evr,ic)

  implicit none

  integer,          intent(in)    :: its,nb
  double precision, intent(inout) :: ev(its)
  double precision, intent(inout) :: evr(its)
  double precision, intent(out)   :: de(its)
  integer,          intent(out)   :: ic
  double precision, intent(in)    :: thr
  double precision, intent(in)    :: ef

  integer :: i

  ev=ev*ef
  do i=1,its
    de(i)=ev(i)-evr(i)
  enddo
  if(any(abs(de(1:its)).ge.thr)) then
    evr(1:its)=ev(1:its)
    ic=0
    return
  endif
  ic=1
  return

end subroutine

subroutine autobasis_mode_results(id,isym,its,iter,nfi,mpi,ev,evr,de,iprt)

  implicit none

  integer,                          intent(in)  :: id
  integer,                          intent(in)  :: isym
  integer,                          intent(in)  :: its
  integer,                          intent(in)  :: iter,nfi,mpi
  double precision, dimension(its), intent(in)  :: ev,evr,de
  integer,                          intent(in)  :: iprt

  integer, save :: init=0
  integer :: ieig

  double precision :: e0,e0r

  if(iprt.eq.0) return
  if(init.eq.0) then
    init=1
    write(6,'(/1x,"MODE"," SYM","  IT"," NFU"," MPU","      EV  ","      EVR ","    CONV  ")') 
  endif
  e0=ev(1)
  e0r=evr(1)
  do ieig=1,its
    if(ieig.eq.1) then
      write(6,'(1x,5I4,2F10.2,F10.4)') id,2-isym,iter,nfi,mpi,ev(ieig),evr(ieig),de(ieig)
    else
      write(6,'(1x,20x,2F10.2,F10.4)') ev(ieig)-e0,evr(ieig)-e0r,de(ieig)
    endif
  enddo
  return

end subroutine
