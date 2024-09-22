program NucVib

  use mod_version
  use mod_conversion
  use mod_parameters
  use mod_potential
  use mod_basis
  use mod_hermite
  use mod_matrix
  use mod_double_well
  use mod_expectation
  use mod_density
 
  implicit none

  logical :: ldvr 
 
  character(len=100) ctitle
  character(len=2)   catom
  character(len=50)  rform

  integer :: iko,jko
  integer :: i,ii,jj
  integer :: ic,ieig
  integer :: isum
  integer :: ibas,jbas
  integer :: kmax
  integer, allocatable, dimension(:) :: dstates
  
  double precision :: mass
  double precision :: mfakt,efakt
  double precision :: co
  double precision :: e0,cc,cmax
  double precision :: dens,densr
  double precision,              dimension(8)     :: dat
  double precision, allocatable, dimension(:,:)   :: hess
  double precision, allocatable, dimension(:)     :: om
  double precision, allocatable, dimension(:)     :: ylam
  double precision, allocatable, dimension(:,:)   :: qco

  double precision, allocatable, dimension(:)     :: var
  double precision, allocatable, dimension(:,:)   :: cov
  double precision, allocatable, dimension(:,:)   :: cor

  ! Functions
  character        :: StrUpCase
  double precision :: convert_atlab_to_charge

  WRITE(6,'(/1x,49("="),/2x,14x,A,A,A,i4,A,/2x,A,/1x,49("="),/2x,A,A,/1x,49("="))') &
         "NucVIB ",trim(cver)," (",idat,")", &
  "C) Dr. Benjamin Schroeder <bschroe4 AT gwdg.de>","SHA1:  ",csha
  read(5,'(A100)') ctitle
  write(6,'(/1x,"JOB NAME:     ",A/)') trim(adjustl(ctitle))
  read(5,'(8F10.8)') dat(1:8)
  ldvr=dat(1).lt.0
  nko=abs(dat(1))
  nc=dat(2)
  neig=dat(3)
  ndens=abs(dat(4))
! if(ndens.gt.1) ndens=1
  iunit=dat(5)+0.1d0
  efakt=1.d0
  if(iunit.eq.1) efakt=facte
  iprt=dat(6)
  read(5,'(F20.10)') mass
  mfakt=factm
  if(mass.le.1.d-12) then
    mass=1.d0
    mfakt=1.d0
  endif
  mass=mass*mfakt
  WRITE(6,'(1x,"SETTINGS"/)')
  WRITE(6,'(1x,"COORDINATES:  ",I4)') nko
  WRITE(6,'(1x,"MASS:         ",F15.10)') mass/mfakt
  allocate(nfu(nko))
  allocate(mpu(nko))
  WRITE(6,'(1x,"POTENTIAL:    ",I4)') nc
  allocate(pot(nko,nc))
  allocate(cv(nc))
  WRITE(6,'(1x,"UNITS:        ")',advance='NO') 
  if(iunit.eq.1) then
    WRITE(6,'("   CM-1")') 
  else
    WRITE(6,'("   A.U.")') 
  endif
  WRITE(6,'(1x,"EIGENVALS:    ",I4)') neig
  WRITE(6,'(1x,"DENSITIES:    ")',advance='NO') 
  if(ndens.gt.neig) ndens=neig
  if(ndens.ne.0) then
    WRITE(6,'("   YES  NDENS:",I3)') ndens 
  else
    WRITE(6,'("   NO")') 
  endif
  WRITE(6,'(1x,"INFO:         ",I4)') iprt
  allocate(nu(nko))
  allocate(maxpot(nko))
  do ic=1,nc
    read(5,*) co,nu
    cv(ic)=co
    do iko=1,nko
      pot(iko,ic)=nu(iko)
      if(nu(iko).gt.maxpot(iko)) maxpot(iko)=nu(iko)
    enddo
  enddo
  deallocate(nu)
  write(6,'(/1x,"POTENTIAL"/)')
  do ic=1,nc
    write(6,'(1x,I5,":")',advance='NO') ic
    do iko=1,nko
      write(6,'(I3)',advance='NO') pot(iko,ic)
    enddo
    write(6,'(F17.12)',advance='NO') cv(ic)
    write(6,*)
  enddo
  ! Build the Hessian matrix
  allocate(hess(nko,nko))
  do ic=1,nc
    ii=0
    jj=0
    isum=0
    do iko=1,nko
      isum=isum+pot(iko,ic)
      if(pot(iko,ic).le.2.and.pot(iko,ic).gt.0) then
        if(ii.eq.0) then
          ii=iko
        else
          jj=iko
        endif 
      endif
    enddo
    if(isum.ne.2) cycle
    if(jj.eq.0) then ! diagonal term
      hess(ii,ii)=2.d0*cv(ic)
    else
      hess(ii,jj)=cv(ic)
      hess(jj,ii)=hess(ii,jj)
    endif
  enddo
! if(iprt.ne.0) then
    write(6,'(/1x,"HESSIAN"/)') 
    do iko=1,nko
      write(6,'(1x,3F10.6)') (hess(jko,iko),jko=1,iko)
    enddo
! endif
  ! mass-weight
  do iko=1,nko
    do jko=1,nko
      hess(jko,iko)=hess(jko,iko)/mass
    enddo
  enddo
! if(iprt.ne.0) then
    write(6,'(/1x,"MASS-WEIGHTED HESSIAN"/)') 
    do iko=1,nko
      write(6,'(1x,3F10.6)') (hess(jko,iko),jko=1,iko)
    enddo
! endif
  allocate(qco(nko,nko))
  allocate(ylam(nko),om(iko))
  call DIAG(nko,nko,hess,ylam,qco,0)                                          
  ! Phase convention (max coeff is positive)
  do iko=1,nko
    cmax=0.d0
    do jko=1,nko
      if(abs(cmax).lt.abs(qco(jko,iko))) cmax=qco(jko,iko)
    enddo
    if(cmax.lt.0.d0) then
      do jko=1,nko
        qco(jko,iko)=-qco(jko,iko)
      enddo
    endif
  enddo
! if(iprt.ne.0) write(6,'(/1x,"HARMONICS"/)') 
  write(6,'(/1x,"HARMONICS"/)') 
  do iko=1,nko 
    if(abs(ylam(iko)).lt.1.d-12) ylam(iko)=0.d0
    om(iko)=sqrt(abs(ylam(iko)))
    if(ylam(iko).lt.0.d0) then
      ylam(iko)=abs(ylam(iko))
      om(iko)=-om(iko)
    endif
!   if(iprt.ne.0) write(6,'(1x,I2,F10.3,3F10.6)') iko,om(iko)*efakt,(qco(jko,iko),jko=1,nko)
    write(6,'(1x,I2,F10.3,3F10.6)') iko,om(iko)*efakt,(qco(jko,iko),jko=1,nko)
    if(ylam(iko).gt.1.d-12) then
      ylam(iko)=1.d0/sqrt(abs(om(iko)))
    else
      ylam(iko)=1.d0
    endif
  enddo
! if(all(maxpot.eq.2)) stop
  ! remove mass-weighting from qcoords (transform directly to cartesian displacements)
  do iko=1,nko
    do jko=1,nko
      qco(jko,iko)=qco(jko,iko)/sqrt(mass)
    enddo
  enddo
  Eoff=0.d0
! if(any(om.lt.0.d0)) call double_well(nko,nc,cv,pot,om,ylam,qco)
  om=abs(om)
  ! number of basis functions and integration points
  read(5,'(8F10.8)') dat
  if(nint(dat(7)).gt.0) then
    call autobasis(nko,nc,cv,pot,maxpot,om,ylam,qco,mass,nfu,mpu,nint(dat(7)),nint(dat(8)))
  else
    do iko=1,nko
      nfu(iko)=dat(iko)
    enddo
    do iko=1,nko
      mpu(iko)=dat(nko+iko)+0.1d0
      if(mpu(iko).eq.0) mpu(iko)=0.5*(2*abs(nfu(iko))+maxpot(iko))+1
    enddo
  endif
  deallocate(maxpot)
  if(ndens.ne.0) then
!   molecular system
    read(5,*) nat
    cc=1.d0
    if(nat.lt.0) then
      cc=1.d0/factr
      nat=abs(nat)
    endif
    allocate(xyz(3,nat))
    allocate(ztag(nat))
    allocate(zat(nat))
    do iat=1,nat
      read(5,*) catom,(xyz(ixyz,iat),ixyz=1,3)
      call xStrUpCase(len(catom),catom,ztag(iat))
      zat(iat)=int(convert_atlab_to_charge(ztag(iat)))
    enddo
    read(5,*) iquant
!   cube definition
    allocate(cube(2,3))
    allocate(ngrid(3))
    allocate(isc(3))
    do iko=1,3  
      read(5,*) cube(1,iko),cube(2,iko),ngrid(iko),isc(iko)
      if(isc(iko).eq.0) isc(iko)=1
      do iat=1,nat
        xyz(iko,iat)=cc*isc(iko)*xyz(iko,iat)
      enddo
    enddo
    call convert_ylam(nko,ylam)
    call convert_qcoord(nko,mass,qco)
!   write(rform,'("(",I3,"I5",")")') ndens
    allocate(dstates(ndens))
    read(5,*) dstates(:)
!   write(6,*) dstates
  endif
  select case(nko)
    case(1)
      nbas=nfu(1)+1
      allocate(bas(nko,nbas))
      call build_basis1D(nfu(1))
    case(2)
      call count_basis2D(nfu(1),nfu(2))
      allocate(bas(nko,nbas))
      call build_basis2D(nfu(1),nfu(2))
    case(3)
      call count_basis3D(nfu(1),nfu(2),nfu(3))
      allocate(bas(nko,nbas))
      call build_basis3D(nfu(1),nfu(2),nfu(3))
  end select
  write(6,'(/1x,"BASIS PER COORD:",3I3)') abs(nfu)
  if(nfu(1).lt.0) then
    nfu(1)=abs(nfu(1))
    write(6,'(/1x,"NORM PRUNED BASIS")') 
  else
    write(6,*)
  endif
  write(6,'(/1x,"TOTAL NUMBER:   ",I5/)') nbas
  allocate(Hmat(nbas,nbas))
  if(nko.eq.1) then
    allocate(Tmat(nbas,nbas))
    allocate(Vmat(nbas,nbas))
  endif
  if(iprt.gt.0) then
    do ibas=1,nbas
      write(6,'(1x,I5,":",3I3)') ibas,(bas(iko,ibas)-1,iko=1,nko)
    enddo
  endif
  nfu=nfu+1
  write(6,'(/1x,"INTEGRATION PTS:",3I3)') mpu
  if(ndens.ne.0) call alloc_qn_operators(nko,nbas)
  select case(nko)
    case(1)
      allocate(H1(mpu(1),nfu(1),3),XQ1(mpu(1)),XJ1(mpu(1)))
      call herpol(mpu(1),nfu(1),H1,XQ1,XJ1,iprt)
      call matrel1d(nko,om,ylam,qco,nc,cv,pot,&
                    nfu(1),mpu(1), &
                    h1,xq1,xj1, &
                    nbas,bas,iprt)
      if(ndens.ne.0) then
        call build_q_operator_1d(nko,nfu(1),mpu(1), &
                                 h1,xq1,xj1, &
                                 nbas,bas,0)
        call build_q2_operator_1d(nko,nfu(1),mpu(1), &
                                  h1,xq1,xj1, &
                                  nbas,bas,0)
        call build_x_operator_1d(nko,ylam,qco,nfu(1),mpu(1), &
                                 h1,xq1,xj1, &
                                 nbas,bas,0)
        call build_x2_operator_1d(nko,ylam,qco,nfu(1),mpu(1), &
                                  h1,xq1,xj1, &
                                  nbas,bas,0)
      endif
    case(2)
      allocate(H1(mpu(1),nfu(1),3),XQ1(mpu(1)),XJ1(mpu(1)))
      allocate(H2(mpu(2),nfu(2),3),XQ2(mpu(2)),XJ2(mpu(2)))
      call herpol(mpu(1),nfu(1),H1,XQ1,XJ1,iprt)
      call herpol(mpu(2),nfu(2),H2,XQ2,XJ2,iprt)
      call matrel2d(nko,om,ylam,qco,nc,cv,pot, &
                    nfu(1),nfu(2),mpu(1),mpu(2), &
                    h1,xq1,xj1,h2,xq2,xj2, &
                    nbas,bas,iprt)
      if(ndens.ne.0) then
        call build_q_operator_2d(nko,nfu(1),nfu(2),mpu(1),mpu(2), &
                                 h1,xq1,xj1,h2,xq2,xj2, &
                                 nbas,bas,0)
        call build_q2_operator_2d(nko,nfu(1),nfu(2),mpu(1),mpu(2), &
                                  h1,xq1,xj1,h2,xq2,xj2, &
                                  nbas,bas,0)
        call build_x_operator_2d(nko,ylam,qco,nfu(1),nfu(2),mpu(1),mpu(2), &
                                 h1,xq1,xj1,h2,xq2,xj2, &
                                 nbas,bas,0)
        call build_x2_operator_2d(nko,ylam,qco,nfu(1),nfu(2),mpu(1),mpu(2), &
                                  h1,xq1,xj1,h2,xq2,xj2, &
                                  nbas,bas,0)
      endif
    case(3)
      allocate(H1(mpu(1),nfu(1),3),XQ1(mpu(1)),XJ1(mpu(1)))
      allocate(H2(mpu(2),nfu(2),3),XQ2(mpu(2)),XJ2(mpu(2)))
      allocate(H3(mpu(3),nfu(3),3),XQ3(mpu(3)),XJ3(mpu(3)))
      call herpol(mpu(1),nfu(1),H1,XQ1,XJ1,iprt)
      call herpol(mpu(2),nfu(2),H2,XQ2,XJ2,iprt)
      call herpol(mpu(3),nfu(3),H3,XQ3,XJ3,iprt)
      call matrel3d(nko,om,ylam,qco,nc,cv,pot, &
                    nfu(1),nfu(2),nfu(3),mpu(1),mpu(2),mpu(3), &
                    h1,xq1,xj1,h2,xq2,xj2,h3,xq3,xj3, &
                    nbas,bas,iprt)
      if(ndens.ne.0) then
        call build_q_operator_3d(nko,nfu(1),nfu(2),nfu(3),mpu(1),mpu(2),mpu(3), &
                                 h1,xq1,xj1,h2,xq2,xj2,h3,xq3,xj3, &
                                 nbas,bas,0)
        call build_q2_operator_3d(nko,nfu(1),nfu(2),nfu(3),mpu(1),mpu(2),mpu(3), &
                                  h1,xq1,xj1,h2,xq2,xj2,h3,xq3,xj3, &
                                  nbas,bas,0)
        call build_x_operator_3d(nko,ylam,qco,nfu(1),nfu(2),nfu(3),mpu(1),mpu(2),mpu(3), &
                                 h1,xq1,xj1,h2,xq2,xj2,h3,xq3,xj3, &
                                 nbas,bas,0)
        call build_x2_operator_3d(nko,ylam,qco,nfu(1),nfu(2),nfu(3),mpu(1),mpu(2),mpu(3), &
                                  h1,xq1,xj1,h2,xq2,xj2,h3,xq3,xj3, &
                                  nbas,bas,0)
      endif
  end select
  if(iprt.gt.1) then
    if(nko.eq.1) then
      write(6,'(/1x,"KINETIC ENERGY MATRIX"/)')
      do ibas=1,nbas
        write(6,'(1x)',advance='NO')
        do jbas=1,nbas
          write(6,'(F8.2)',advance='NO') Tmat(jbas,ibas)*efakt
        enddo
        write(6,*)
      enddo
      write(6,'(/1x,"POTENTIAL ENERGY MATRIX"/)')
      do ibas=1,nbas
        write(6,'(1x)',advance='NO')
        do jbas=1,nbas
          write(6,'(F8.2)',advance='NO') Vmat(jbas,ibas)*efakt
        enddo
        write(6,*)
      enddo
    endif
    write(6,'(/1x,"HAMILTONIAN MATRIX"/)')
    do ibas=1,nbas
      write(6,'(1x)',advance='NO')
      do jbas=1,nbas
        write(6,'(F8.2)',advance='NO') hmat(jbas,ibas)*efakt
      enddo
      write(6,*)
    enddo
  endif
  allocate(xk(nbas,nbas))
  allocate(ev(nbas))
  call DIAG(nbas,nbas,hmat,ev,xk,0)                                          
  write(6,'(/1x,"EIGENVALUES AND EIGENVECTORS")')
  e0=ev(1)
  do ieig=1,min(neig,nbas)
    ! make assignment
    kmax=0
    cmax=0.d0
    do ibas=1,nbas
      cc=xk(ibas,ieig)
      if(cc*cc.lt.cmax*cmax) cycle
      kmax=ibas
      cmax=cc
    enddo
    ! phase convention (largest component should be positive
    if(cmax.lt.0.d0) then
      cmax=-cmax
      do ibas=1,nbas
        xk(ibas,ieig)=-xk(ibas,ieig)
      enddo
    endif 
    ! print eigenvalue and assignment
    write(6,'(/I4,":",2F20.10)',advance='NO') ieig,ev(ieig)*efakt,(ev(ieig)-e0)*efakt
    if(cmax**2.gt.0.8d0) then
      write(6,'(6x,"(")',advance='NO')
      do iko=1,nko-1
        write(6,'(I2,",")',advance='NO') bas(iko,kmax)-1
      enddo
      write(6,'(I2,")")') bas(nko,kmax)-1
    else
      write(6,*)
    endif
    write(6,*)
    ! print eigenvalue and assignment
    jbas=0
    write(6,'(2x)',advance='NO')
    do ibas=1,nbas
      cc=xk(ibas,ieig)**2
      if(cc.lt.0.005d0) cycle
      jbas=jbas+1
      if(jbas.gt.5) then
        jbas=1
        write(6,'(/2x)',advance='NO')
      endif
      write(6,'("|")',advance='NO')
      do iko=1,nko
        write(6,'(I3)',advance='NO') bas(iko,ibas)-1
      enddo
      write(6,'("> : ",F8.6,2x)',advance='NO') xk(ibas,ieig)
    enddo
    write(6,*)
    if(any(dstates.eq.ieig)) then
      write(6,'(/1x,"EXPECTATION VALUES NORMAL MODE SPACE"/)')
      call eval_q_expect(nko,nbas,xk(1,ieig))
      write(6,'(1x,"   <Q>:",3F10.6)') qexp(:)
      call eval_q2_expect(nko,nbas,xk(1,ieig))
!     write(6,'(1x,"<Q**2>:",3F10.6)') q2exp(:)
      allocate(var(3))
      call build_q_var(nko,var)
      write(6,'(1x,"   VAR:",3F10.6)') var(:) 
      if(nko.eq.3) then
        ! Covariance
        call eval_qq_expect(nko,nbas,xk(1,ieig))
        allocate(cov(3,3))
        call build_q_cov(nko,var,cov)
        write(6,'(1x,"   COV:")',advance='NO')
        do iko=1,nko
          write(6,'(3F10.6)',advance='NO') (cov(jko,iko),jko=1,nko)
          if(iko.lt.nko) then
            write(6,'(/8x)',advance='NO')
          else
            write(6,*)
          endif
        enddo
        allocate(cor(3,3))
        call build_cor(nko,var,cov,cor)
        write(6,'(1x,"   COR:")',advance='NO')
        do iko=1,nko
          write(6,'(3F10.6)',advance='NO') (cor(jko,iko),jko=1,nko)
          if(iko.lt.nko) then
            write(6,'(/8x)',advance='NO')
          else
            write(6,*)
          endif
        enddo
      endif
      call eval_x_expect(nko,nbas,xk(1,ieig))
      write(6,'(/1x,"EXPECTATION VALUES CARTESIAN SPACE"/)')
      write(6,'(1x,"   <X>:",3F10.6)') xexp(:)*factr
      call eval_x2_expect(nko,nbas,xk(1,ieig))
!     write(6,'(1x,"<X**2>:",3F10.6)') x2exp(:)*factr*factr
      call build_x_var(nko,var)
      write(6,'(1x,"   VAR:",3F10.6)') var(:) 
      if(nko.eq.3) then
        ! Covariance
        call eval_qq_expect(nko,nbas,xk(1,ieig))
        call build_x_cov(nko,var,cov)
        write(6,'(1x,"   COV:")',advance='NO')
        do iko=1,nko
          write(6,'(3F10.6)',advance='NO') (cov(jko,iko),jko=1,nko)
          if(iko.lt.nko) then
            write(6,'(/8x)',advance='NO')
          else
            write(6,*)
          endif
        enddo
        call build_cor(nko,var,cov,cor)
        write(6,'(1x,"   COR:")',advance='NO')
        do iko=1,nko
          write(6,'(3F10.6)',advance='NO') (cor(jko,iko),jko=1,nko)
          if(iko.lt.nko) then
            write(6,'(/8x)',advance='NO')
          else
            write(6,*)
          endif
        enddo
        deallocate(cov,cor)
      endif
      deallocate(var)
      call density(ieig,nko,nbas,bas,xk(1,ieig),qexp)
    endif
  enddo
  write(6,'(//1x,"NucVib terminated normally")')
  call exit(0)

contains


end program
