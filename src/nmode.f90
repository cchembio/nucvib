module mod_nmode

  implicit none

  integer,          allocatable :: min1D(:),ind(:)
  double precision, allocatable :: max1D(:,:)
  double precision, allocatable :: step(:)

  integer, allocatable, dimension(:)            :: n1D
  integer, allocatable, dimension(:,:)          :: co1D
  integer, allocatable, dimension(:)            :: ind1D
  double precision, allocatable, dimension(:,:) :: V1D
  integer, parameter                            :: maxnc1D=15
  integer, allocatable, dimension(:)            :: nc1D
  integer, allocatable, dimension(:,:,:)        :: ipot1D
  double precision, allocatable, dimension(:,:) :: coeff1D

  integer, allocatable, dimension(:)            :: n2D
  integer, allocatable, dimension(:,:,:)        :: lab2D
  integer, allocatable, dimension(:,:)          :: co2D
  integer, allocatable, dimension(:,:)          :: ind2D
  double precision, allocatable, dimension(:,:) :: V2D
  integer, allocatable, dimension(:)            :: nc2D
  integer, allocatable, dimension(:,:,:)        :: ipot2D
  double precision, allocatable, dimension(:,:) :: coeff2D

  integer, allocatable, dimension(:)            :: n3D
  integer, allocatable, dimension(:,:,:,:)      :: lab3D
  integer, allocatable, dimension(:,:)          :: co3D
  integer, allocatable, dimension(:,:)          :: ind3D
  double precision, allocatable, dimension(:,:) :: V3D
  integer, allocatable, dimension(:)            :: nc3D
  integer, allocatable, dimension(:,:,:)        :: ipot3D
  double precision, allocatable, dimension(:,:) :: coeff3D

  double precision, parameter :: thr1_1D = 0.001 
  double precision, parameter :: thr1_2D = 0.002
  double precision, parameter :: thr1_3D = 0.004 
  double precision, parameter :: thr2_1D = 0.0  
  double precision, parameter :: thr2_2D = 5.d-7
  double precision, parameter :: thr2_3D = 1.d-6
  integer,          parameter :: ifact_fine = 2
  integer                                       :: n1D_fine
  double precision, allocatable, dimension(:)   :: step_fine
  double precision, allocatable, dimension(:,:) :: V1D_fine
  double precision, allocatable, dimension(:,:) :: V2D_fine
  double precision, allocatable, dimension(:,:) :: V3D_fine
  double precision, allocatable, dimension(:,:) :: crit

  integer :: maxpsum

  integer                                       :: ncnd
  integer, allocatable, dimension(:,:)          :: ipotnD
  double precision, allocatable, dimension(:)   :: coeffnD

contains

subroutine nmode_transform(nko,np,scalko,coord,en,w,icut,ecut)

  use mod_symmetry

  implicit none

  integer,          intent(in)    :: nko,np,icut
  double precision, intent(in)    :: scalko(nko)
  double precision, intent(in)    :: coord(nko,np)
  double precision, intent(in)    :: en(np)
  double precision, intent(inout) :: w(np)
  double precision, intent(inout) :: ecut

  integer :: iko,jko
  integer :: ip,jp,ip0
  integer :: ipmin,ipmax
  integer :: i,j,k,l,a,b,c,d
  integer :: ij,ik,jk,ab,ac,bc
  integer :: ijk,abc
  integer :: istat
  integer :: newsym(nko)
  integer :: jcut
  integer :: ounit
  
  double precision :: V0
  double precision :: su
  double precision :: xmax,xmin
  double precision :: Vi,Vij,Vijk
  double precision :: V_xmin,V_xmax

  ! setup
  write(6,'(/1x,"SETTING UP N-MODE EXPANSION"/)')
! write(6,'(1x,"- Indexing",/1x,"NOTE: N1D INCLUDE ORIGIN FOR EACH COORDINATE",/7x,"DUE TO TECHNICAL REASONS." )') 
  ! check for reference potential V(0)
  V0=0.d0
  do ip=1,np
    su=0.d0
    do i=1,nko
      su=su+abs(coord(i,ip))
    enddo
    if(su.gt.1.d-6) cycle
    ip0=ip
    V0=en(ip)
  enddo
! if(abs(V0).lt.1.d-9) write(6,'(/1x,"!!! NOTE !!! NO REFERENCE POTENTIAL FOUND. ASSUMING POTENTIAL", &
!                              /13x," ALREADY REFERENCED ACCORDINGLY."/)') 
  write(6,'(/1x,"****** V0: ",F16.10/)') V0
  allocate(ind(nko))
  allocate(n1D(nko))
  allocate(min1D(nko))
  allocate(max1D(nko,2))
  allocate(degen(nko,nko))
  ! determine steplengths
  allocate(step(nko))
  step=0.d0
  do i=1,nko
    jp=0
    do ip=1,np
      su=0.d0
      do j=1,nko
        if(j.eq.i) cycle
        su=su+abs(coord(j,ip))
      enddo
      if(su.gt.1.d-6) cycle
      if(su+abs(coord(i,ip)).lt.1.d-6) cycle
      jp=jp+1
      step(i)=step(i)+(-1)**jp*coord(i,ip)
      if(jp.eq.2) exit
    enddo
    step(i)=abs(step(i))
  enddo 
  ! setup indexing (use step length and min/max in 1D)
  newsym=sym
  jcut=icut
  open(newunit=ounit,file='xfit.dat',status='REPLACE')
  do iko=1,nko
    xmin=9.d9
    xmax=-9.d9
    ! set ad hoc icut if not user specified this should ensure "balanced" 1D potentials
    ! We take the lower value of the E(xmin)/E(xmax) and add safety 200 cm-1 (symmetry, numerics, ...)
    if(icut.eq.0) then
      do ip=1,np
        su=0.d0
        do jko=1,nko
          if(jko.eq.iko) cycle
          su=su+abs(coord(jko,ip))
        enddo
        if(su.gt.1.d-6) cycle
        if(coord(iko,ip).gt.xmax) then
          xmax=coord(iko,ip)
          V_xmax=en(ip)-V0
        endif
        if(coord(iko,ip).lt.xmin) then
          xmin=coord(iko,ip)
          V_xmin=en(ip)-V0
        endif
      enddo
      jcut=1
      ecut=min(V_xmin,V_xmax)+0.000911
      xmin=9.d9
      xmax=-9.d9
      write(6,'(1x,"MODE ",I1," CUTOFF SET TO [CM-1]:",F10.2)') iko, ecut*219474.63
    endif
    do ip=1,np
      su=0.d0
      do jko=1,nko
        if(jko.eq.iko) cycle
        su=su+abs(coord(jko,ip))
      enddo
      if(su.gt.1.d-6) cycle
      if(jcut.eq.1.and.en(ip)-V0.gt.ecut) cycle
      if(coord(iko,ip).gt.xmax) then
        xmax=coord(iko,ip)
        ipmax=ip
      endif
      if(coord(iko,ip).lt.xmin) then
        xmin=coord(iko,ip)
        ipmin=ip
      endif
    enddo
    max1D(iko,1)=xmin
    max1D(iko,2)=xmax
    write(ounit,'(2F15.8)') xmin,xmax
    min1D(iko)=nint(xmin/step(iko))
    n1D(iko)=nint((xmax-xmin)/step(iko))+1
    ! check if 1D has symmetry
    if(abs(en(ipmax)-en(ipmin)).lt.1.d-10) then
      if(sym(iko).eq.0) then
        newsym(iko)=1
      endif
    else if(xmax-xmin.gt.1.d-4) then ! check if we have unequal extention in pos/neg direction
      if(abs(en(ipmin-2*min1D(iko)+1)-en(ipmin)).lt.1.d-10) then
        newsym(iko)=1
      else
        if(sym(iko).ne.0) newsym(iko)=0
      endif             
    else
      if(sym(iko).ne.0) newsym(iko)=0
    endif
!   write(6,'(I4,2x,2F10.4,2i5)') i,xmin,xmax,n1D(iko),min1D(iko)
  enddo
  close(unit=ounit)
  if(icut.eq.0) write(6,*)
  write(6,'(1x,"*** STEPS: ",3F10.4)') step
  write(6,'(1x,"*** MIN1D: ",3(3x,I3,4x))') abs(MIN1D)
  write(6,'(1x,"***** N1D: ",3(3x,I3,4x))') N1D-1
  ip=count((sym-newsym).ne.0)
  if(ip.ne.0) then
    write(6,'(1x,"***** SYM: ",3(3x,I3,4x)," !!!SYMMETRY ADJUSTED!!!")') newsym
    sym=newsym
  else
    write(6,'(1x,"***** SYM: ",3(3x,I3,4x))') sym
  endif
  ! 1D potential conversion
  write(6,'(/1x,"- 1D potentials"/)')
  write(6,'(1x,"*** DIFFERENCE POTENTIAL DUMPED TO: 1D.pot"/)')
  open(unit=11,file='1D.pot',status='REPLACE')
  allocate(V1D(maxval(n1D),nko))
  allocate(co1D(maxval(n1D),nko))
  V1D=0.d0
  co1D=0
  write(11,'(3F10.4,2F15.10,2F10.4)') 0.d0, 0.d0, 0.d0, en(ip0),0.d0, 0.d0
  write(6,'(1x,"           ",9x,"     ",3x,"          ","  ACTUAL","  FORMAL")')
  do iko=1,nko
    jp=0
    do ip=1,np
      su=0.d0
      do jko=1,nko
        if(jko.eq.iko) cycle
        su=su+abs(coord(jko,ip))
      enddo
      if(su.gt.1.d-6) cycle
      do jko=1,nko
        ind(jko)=nint(coord(jko,ip)/step(jko))-min1D(jko)+1
      enddo
      jp=jp+1
      if(any(ind.le.0).or.ind(iko).gt.n1D(iko)) then
        w(ip)=0.d0
        cycle
      endif
      Vi=en(ip)-V0
      V1D(ind(iko),iko)=Vi
      co1D(ind(iko),iko)=ip
      if(en(ip).gt.1.d-9) write(11,'(3F10.4,2F15.10,2F10.2)') (scalko(jko)*coord(jko,ip),jko=1,nko),en(ip),Vi,Vi*219474.63d0,w(ip)
    enddo
    write(6,'(1x,"******* I: ",I3,6x,"   I:",I3"   N1D(I):",2I8)') iko,iko,n1D(iko)-1,jp-1
  enddo
  close(11)
  ! Check for degeneracy
  degen=0
  do iko=1,nko-1
    do jko=iko+1,nko
      if(.not.any(V1D(:,iko).ne.V1D(:,jko))) then
        degen(iko,jko)=1 
        degen(jko,iko)=1
      endif
    enddo
  enddo
! write(6,'(/1x,"*** DEGEN: ",3(3x,I3,4x))') ((degen(jko,iko),jko=iko+1,nko),iko=1,nko-1)
  ! We can now construct the "practical" multiplication table
  call build_mult_tab()
  open(unit=11,file='2D.pot',status='REPLACE')
  write(6,'(/1x,"- 2D potentials"/)')
  write(6,'(1x,"*** DIFFERENCE POTENTIAL DUMPED TO: 2D.pot"/)')
  allocate(n2D(nko*(nko-1)/2))
  allocate(lab2D(maxval(n1D),maxval(n1D),nko*(nko-1)/2))
  allocate(V2D(maxval(n1D)**2,nko*(nko-1)/2))
  allocate(co2D(maxval(n1D)**2,nko*(nko-1)/2))
  lab2D=0
  V2D=0.d0
  co2D=0
  ij=0
  write(6,'(1x,"           ",9x,"     ",3x,"          ","  ACTUAL","  FORMAL")')
  do i=1,nko-1
    do j=i+1,nko
      ij=ij+1
      ab=0
      jp=0
      do ip=1,np
        su=0.d0
        do k=1,nko
          if(k.eq.i.or.k.eq.j) cycle
          su=su+abs(coord(k,ip))
        enddo
        if(su.gt.1.d-6) cycle
        if(abs(coord(i,ip)).lt.1.d-9) cycle
        if(abs(coord(j,ip)).lt.1.d-9) cycle
        do k=1,nko
          ind(k)=nint(coord(k,ip)/step(k))-min1D(k)+1
        enddo
        jp=jp+1
        if(any(ind.le.0).or.ind(i).gt.n1D(i).or.ind(j).gt.n1D(j)) then
          w(ip)=0.d0
          cycle
        endif
        ab=ab+1
        Vij=en(ip)-V0
!       write(6,'(3I5,2x,2F15.10)') ind,V1D(ind(i),i),V1D(ind(j),j)
        Vij=Vij-V1D(ind(i),i)-V1D(ind(j),j)
        lab2D(ind(i),ind(j),ij)=ab
        V2D(ab,ij)=Vij
        co2D(ab,ij)=ip
        write(11,'(3F10.4,2F15.10,2F10.2)') (scalko(k)*coord(k,ip),k=1,nko),en(ip),Vij,Vij*219474.63d0,w(ip)
!       if(abs(w(ip)).gt.1.d-9) jp=jp+1
      enddo
      n2D(ij)=ab
      write(6,'(1x,"***** I,J: ",2I3,3x,"  IJ:",I3"  N2D(IJ):",2I8)') i,j,ij,ab,jp
    enddo
  enddo
  close(11)
  open(unit=11,file='3D.pot',status='REPLACE')
  write(6,'(/1x,"- 3D potentials"/)')
  write(6,'(1x,"*** DIFFERENCE POTENTIAL DUMPED TO: 3D.pot"/)')
  allocate(n3D(nko*(nko-1)*(nko-2)/6))
  allocate(lab3D(maxval(n1D),maxval(n1D),maxval(n1D),nko*(nko-1)*(nko-2)/6))
  allocate(V3D(maxval(n1D)**3,nko*(nko-1)*(nko-2)/6))
  allocate(co3D(maxval(n1D)**3,nko*(nko-1)*(nko-2)/6))
  lab3D=0
  V3D=0.d0
  co3D=0
  ijk=0
  write(6,'(1x,"           ",9x,"     ",3x,"          ","  ACTUAL","  FORMAL")')
  do i=1,nko-2
    do j=i+1,nko-1
      do k=j+1,nko
        ijk=ijk+1
        abc=0
        jp=0
        loop2: do ip=1,np
          do l=1,nko
            if(abs(coord(l,ip)).lt.1.d-9) cycle loop2
          enddo
          do l=1,nko
            ind(l)=nint(coord(l,ip)/step(l))-min1D(l)+1
          enddo
          jp=jp+1
          if(any(ind.le.0).or.ind(i).gt.n1D(i).or.ind(j).gt.n1D(j).or.ind(k).gt.n1D(k)) then
            w(ip)=0.d0
            cycle
          endif
          abc=abc+1
          Vijk=en(ip)-V0
          Vijk=Vijk-V1D(ind(i),i)-V1D(ind(j),j)-V1D(ind(k),k)
          ab=lab2D(ind(i),ind(j),1)
          Vijk=Vijk-V2D(ab,1)
          ac=lab2D(ind(i),ind(k),2)
          Vijk=Vijk-V2D(ac,2)
          bc=lab2D(ind(j),ind(k),3)
          Vijk=Vijk-V2D(bc,3)
          lab3D(ind(i),ind(j),ind(k),ijk)=abc
          V3D(abc,ijk)=Vijk
          co3D(abc,ijk)=ip
          write(11,'(3F10.4,2F15.10,2F10.2)') (scalko(l)*coord(l,ip),l=1,nko),en(ip),Vijk,Vijk*219474.63d0,w(ip)
        enddo loop2
        n3D(ijk)=abc
        write(6,'(1x,"*** I,J,K: ",3I3," IJK:",I3" N3D(IJK):",2I8)') i,j,k,ijk,abc,jp
      enddo
    enddo
  enddo
  close(11)
  return

end subroutine

subroutine nmode_init_1D_pots(nko,i)

  implicit none

  integer, intent(in)  :: nko
  integer, intent(out) :: i

  write(6,'(/1x,"ITERATIVE SURFACE FITTING"/)')
  i=0
  allocate(nc1D(nko))
  allocate(coeff1D(maxnc1D,nko))
  allocate(ipot1D(maxnc1D,nko,nko))
  allocate(ind1D(maxval(n1d)))
  nc1D=0
  ind1D=0
  coeff1D=0.d0
  ipot1D=0

end subroutine

subroutine nmode_init_2D_pots(nko,ij)

  use mod_tools, only: nCk

  implicit none

  integer, intent(in)  :: nko
  integer, intent(out) :: ij

  integer :: nij
  integer :: maxnc2D

  ij=0
  nij=nCk(nko,2)
  maxnc2D=maxnc1D**2
  allocate(nc2D(nij))
  allocate(coeff2D(maxnc2D,nij))
  allocate(ipot2D(maxnc2D,nko,nij))
  allocate(ind2D(maxval(n1d)-1,2))
  nc2D=0
  ind2D=0
  coeff2D=0.d0
  ipot2D=0

end subroutine

subroutine nmode_init_3D_pots(nko,ijk)

  use mod_tools, only: nCk

  implicit none

  integer, intent(in)  :: nko
  integer, intent(out) :: ijk

  integer :: nijk
  integer :: maxnc3D

  ijk=0
  nijk=nCk(nko,3)
  maxnc3D=maxnc1D**3
  allocate(nc3D(nijk))
  allocate(coeff3D(maxnc3D,nijk))
  allocate(ipot3D(maxnc3D,nko,nijk))
  allocate(ind3D(maxval(n1d)-1,3))
  nc3D=0
  ind3D=0
  coeff3D=0.d0
  ipot3D=0

end subroutine

subroutine nmode_collect_PES(nko,nd)

  implicit none

  integer, intent(in) :: nko,nd

  integer :: ic,icnd
  integer :: iko,jko,kko,lko
  integer :: i,ij,ijk

  if(allocated(ipotnd)) deallocate(ipotnd)
  if(allocated(coeffnd)) deallocate(coeffnd)
  !
  ncnd=0
  i=0
  do iko=1,nko
    i=i+1
    ncnd=ncnd+nc1D(i) 
  enddo
  if(nd.gt.1) then
    ij=0
    do iko=1,nko-1
      do jko=iko+1,nko
        ij=ij+1
        ncnd=ncnd+nc2D(ij)
      enddo
    enddo
    if(nd.gt.2) then
      ijk=0
      do iko=1,nko-2
        do jko=iko+1,nko-1
          do kko=jko+1,nko
            ijk=ijk+1
            ncnd=ncnd+nc3D(ijk)
          enddo
        enddo
      enddo
    endif
  endif
  !
  allocate(ipotnd(ncnd,nko))
  allocate(coeffnd(ncnd))
  !
  icnd=0
  i=0
  do iko=1,nko
    i=i+1
    do ic=1,nc1D(i)
      icnd=icnd+1
      do jko=1,nko
        ipotnd(icnd,jko)=ipot1D(ic,jko,i)
      enddo
      coeffnd(icnd)=coeff1D(ic,i)
    enddo 
  enddo
  if(nd.gt.1) then
    ij=0
    do iko=1,nko-1
      do jko=iko+1,nko
        ij=ij+1
        do ic=1,nc2D(ij)
          icnd=icnd+1
          do kko=1,nko
            ipotnd(icnd,kko)=ipot2D(ic,kko,ij)
          enddo
          coeffnd(icnd)=coeff2D(ic,ij)
        enddo 
      enddo
    enddo
    if(nd.gt.2) then
      ijk=0
      do iko=1,nko-2
        do jko=iko+1,nko-1
          do kko=jko+1,nko
            ijk=ijk+1
            do ic=1,nc3D(ijk)
              icnd=icnd+1
              do lko=1,nko
                ipotnd(icnd,lko)=ipot3D(ic,lko,ijk)
              enddo
              coeffnd(icnd)=coeff3D(ic,ijk)
            enddo 
          enddo
        enddo
      enddo
    endif
  endif
  return

end subroutine

subroutine nmode_print_PES(nko)

  implicit none

  integer, parameter :: iunit=20

  integer,intent(in) :: nko

  integer :: icnd,iko

  open(unit=iunit,file='nmode.pot',status='REPLACE')
  do icnd=1,ncnd
    if(abs(coeffnd(icnd)).lt.1.d-10) cycle
    write(iunit,'(F20.15)',advance='NO') coeffnd(icnd) 
    do iko=1,nko
      write(iunit,'(I3)',advance='NO') ipotnd(icnd,iko)
    enddo
    write(iunit,*)
  enddo
  close(unit=iunit)
  return

end subroutine

subroutine nmode_build_pot_1D(it,i,isym,npi)

  use mod_symmetry, only: sym_product_1D

  implicit none

  integer, intent(inout) :: it
  integer, intent(in)    :: i
  integer, intent(in)    :: isym,npi

  integer :: p,psum,psumr
  integer :: ip
  integer :: j,k
  integer :: nc,ncr,icnt

  it=it+1
  ipot1D(:,:,i)=0
  psum=2
  p=1
  if(isym.ne.1) p=2
  nc=0
  psumr=0
  icnt=0
  do 
    ncr=nc
    do ip=psumr+1,psum
      if(sym_product_1D(isym,ip).ne.1) cycle
      nc=nc+1
      ipot1D(nc,i,i)=ip
    enddo
    if(nc.ne.ncr) icnt=icnt+1
    if(icnt.eq.it) exit
    if(psum.eq.npi-1) exit
    psumr=psum
    psum=psum+p
  enddo
  nc1D(i)=nc
  return

end subroutine

subroutine nmode_build_pot_2D(it,i,j,ij,isym,npi,jsym,npj)

  use mod_symmetry, only: degen,mult,sym_product_2D

  implicit none

  integer, intent(inout) :: it
  integer, intent(in)    :: i,j,ij
  integer, intent(in)    :: isym,npi
  integer, intent(in)    :: jsym,npj

  integer :: psum
  integer :: ip,jp
  integer :: nc,ncr,icnt
  
  it=it+1 
  ipot2D(:,:,ij)=0
  nc=0
  psum=2
! if(degen(i,j).eq.1) then
!   psum=psum+2
! else if(min(isym,jsym).ne.1) then
!   psum=psum+1
! endif
  nc=0
  icnt=0
  do
    ncr=nc
    do ip=psum-1,1,-1
      if(ip+mod(ip,2).gt.npi) cycle
      jp=psum-ip
      if(jp+mod(jp,2).gt.npj) cycle
      if(sym_product_2D(isym,ip,jsym,jp).ne.1) cycle
      nc=nc+1
      ipot2D(nc,i,ij)=ip
      ipot2D(nc,j,ij)=jp
    enddo
    if(nc.ne.ncr) icnt=icnt+1
    if(icnt.eq.it) exit
    if(psum.eq.2*min(npi,npj)) exit
    psum=psum+1
  enddo
  nc2D(ij)=nc
  maxpsum=psum
  return

end subroutine

subroutine nmode_build_pot_3D(it,i,j,k,ijk,isym,npi,jsym,npj,ksym,npk)

  use mod_symmetry, only: degen,sym_product_3D

  implicit none

  integer, intent(inout) :: it
  integer, intent(in)    :: i,j,k,ijk
  integer, intent(in)    :: isym,npi
  integer, intent(in)    :: jsym,npj
  integer, intent(in)    :: ksym,npk

  integer :: ijksu
  integer :: psum
  integer :: ip,jp,kp
  integer :: nc,ncr,icnt

  it=it+1 
  ipot3D(:,:,ijk)=0
  ijksu=isym+jsym+ksym
  psum=3
! if(sum(degen)/2.eq.1) psum=psum+2
! if(ijksu.eq.6) psum=6
  nc=0
  icnt=0
  do 
    ncr=nc
    do ip=psum,1,-1
      if(ip+mod(ip,2).gt.npi) cycle
!     if(ip.gt.nc1D(i)*(1+isym)) cycle
!     if(jksu.eq.0.and.isym.eq.1.and.mod(ip,2).eq.1) cycle
      do jp=psum,1,-1
        if(jp+mod(jp,2).gt.npj) cycle
!       if(jp.gt.nc1D(j)*(1+jsym)) cycle
!       if(iksu.eq.0.and.jsym.eq.1.and.mod(jp,2).eq.1) cycle
        do kp=psum,1,-1
          if(kp+mod(kp,2).gt.npk) cycle
!         if(kp.gt.nc1D(k)*(1+ksym)) cycle
!         if(ijsu.eq.0.and.ksym.eq.1.and.mod(kp,2).eq.1) cycle
          ! Sum rules for symmetric pairs with one non-symmetric mode
!         if(ijsu.eq.2.and.ksym.eq.0.and.mod(ip+jp,2).eq.1) cycle
!         if(iksu.eq.2.and.jsym.eq.0.and.mod(ip+kp,2).eq.1) cycle
!         if(jksu.eq.2.and.isym.eq.0.and.mod(jp+kp,2).eq.1) cycle
          ! Missing the "all modes are symmetric" case here 
          ! but when would that occur in practice --> FHF-
          if(sym_product_3D(isym,ip,jsym,jp,ksym,kp).ne.1) cycle
          if(ip+jp+kp.ne.psum) cycle
          nc=nc+1
          ipot3D(nc,i,ijk)=ip
          ipot3D(nc,j,ijk)=jp
          ipot3D(nc,k,ijk)=kp
        enddo
      enddo
    enddo
    if(nc.ne.ncr) icnt=icnt+1
    if(icnt.eq.it) exit
    if(psum.eq.3*min(npi,min(npj,npk)))exit
    psum=psum+1
  enddo
  nc3D(ijk)=nc
  maxpsum=psum
  return

end subroutine

subroutine build_fine_grid_1D(nko)

  implicit none

  integer, intent(in) :: nko

  integer, save :: init=0
 
  if(init.eq.1) return
  n1D_fine=ifact_fine*maxval(n1D,1)
  allocate(V1D_fine(n1D_fine,nko))
  allocate(step_fine(nko))
  step_fine(:)=(max1D(:,2)-max1D(:,1))/(n1D_fine-1)
  allocate(crit(2,2))
  init=1
  return

end subroutine

subroutine build_fine_grid_2D(nko)

  implicit none

  integer, intent(in) :: nko

  integer, save :: init=0
  integer       :: nn
 
  if(init.eq.1) return
  nn=nko*(nko-1)/2
  allocate(V2D_fine(n1D_fine**2,nn))
  init=1
  return

end subroutine

subroutine build_fine_grid_3D(nko)

  implicit none

  integer, intent(in) :: nko

  integer, save :: init=0
  integer       :: nnn
 
  if(init.eq.1) return
  nnn=nko*(nko-1)*(nko-2)/6
  allocate(V3D_fine(n1D_fine**3,nnn))
  init=1
  return

end subroutine

subroutine eval_fine_grid_1D(nko,iter,idx,i,nc,cv,ip,ncm,iconv)

  implicit none

  integer,          intent(in)  :: nko,iter
  integer                       :: idx,i
  integer,          intent(in)  :: nc,ncm
  double precision, intent(in)  :: cv(nc)
  integer,          intent(in)  :: ip(ncm,nko)
  integer,          intent(out) :: iconv

  double precision :: potfu
  double precision :: V
  double precision :: x(1)

  integer :: igx,ng

  iconv = -1
  if(iter.gt.1) iconv=0
  x(1)=max1D(idx,1)-step_fine(idx)
  ng=0
  do igx=1,n1D_fine
    x(1)=x(1)+step_fine(idx)
    ng=ng+1
    V = potfu(1,x,nc,cv,ip) 
    V1D_fine(ng,idx) = V   
  enddo
  call chk_conv_1D(i,iconv)
  return

end subroutine

subroutine eval_fine_grid_2D(nko,iter,idx,jdx,ij,nc,cv,ip,ncm,iconv)

  implicit none

  integer,          intent(in)  :: nko,iter
  integer,          intent(in)  :: idx,jdx,ij
  integer,          intent(in)  :: nc,ncm
  double precision, intent(in)  :: cv(nc)
  integer,          intent(in)  :: ip(ncm,nko)
  integer,          intent(out) :: iconv

  double precision :: potfu
  double precision :: V
  double precision :: x(2)

  integer :: igx,jgx,ng
 
  iconv = -1
  if(iter.gt.1) iconv=0
  ng=0
  x(1)=max1D(idx,1)-step_fine(idx)
  do igx=1,n1D_fine
    x(1)=x(1)+step_fine(idx)
    if(abs(x(1)).lt.1.d-9) cycle
    x(2)=max1D(jdx,1)-step_fine(jdx)
    do jgx=1,n1D_fine
      x(2)=x(2)+step_fine(jdx)
      if(abs(x(2)).lt.1.d-9) cycle
      V = potfu(2,x,nc,cv,ip) 
      ng=ng+1
      V2D_fine(ng,ij) = V   
    enddo
  enddo
  call chk_conv_2D(ij,iconv)
  return

end subroutine

subroutine eval_fine_grid_3D(nko,iter,idx,jdx,kdx,ijk,nc,cv,ip,ncm,iconv)

  implicit none

  integer,          intent(in)  :: nko,iter
  integer,          intent(in)  :: idx,jdx,kdx,ijk
  integer,          intent(in)  :: nc,ncm
  double precision, intent(in)  :: cv(nc)
  integer,          intent(in)  :: ip(ncm,nko)
  integer,          intent(out) :: iconv

  double precision :: potfu
  double precision :: V
  double precision :: x(3)

  integer :: igx,jgx,kgx,ng

  iconv = -1
  if(iter.gt.1) iconv=0
  ng=0
  x(1)=max1D(idx,1)-step_fine(idx)
  do igx=1,n1D_fine
    x(1)=x(1)+step_fine(idx)
    if(abs(x(1)).lt.1.d-9) cycle
    x(2)=max1D(jdx,1)-step_fine(jdx)
    do jgx=1,n1D_fine
      x(2)=x(2)+step_fine(jdx)
      if(abs(x(2)).lt.1.d-9) cycle
      x(3)=max1D(kdx,1)-step_fine(kdx)
      do kgx=1,n1D_fine
        x(3)=x(3)+step_fine(kdx)
        if(abs(x(3)).lt.1.d-9) cycle
        V = potfu(3,x,nc,cv,ip) 
        ng=ng+1
        V3D_fine(ng,ijk) = V   
      enddo
    enddo
  enddo
  call chk_conv_3D(ijk,iconv)
  return

end subroutine

subroutine chk_conv_1D(isurf,iconv)

  implicit none 

  integer, intent(in)  :: isurf
  integer, intent(out) :: iconv

  double precision       :: tau, taur

  integer :: ig,ng

  crit(1,1) = crit(2,1)
  tau=0.d0 
  ng=0
  do ig=1,n1D_fine
    ng=ng+1
    if(ig.eq.1.or.ig.eq.n1D_fine) cycle
    tau = tau + abs(V1D_fine(ng,isurf))
  enddo
  tau = tau/(n1D_fine-2)
  crit(2,1) = tau
  if(iconv.lt.0) then
    crit(1,1) = tau
    return
  endif
  taur = crit(1,1)
  if(abs(taur/tau-1.d0).lt.thr1_1D) iconv=1
! if(taur/tau-1.d0.lt.0.d0) iconv=0
  return

end subroutine

subroutine chk_conv_2D(isurf,iconv)

  implicit none 

  integer, intent(in)  :: isurf
  integer, intent(out) :: iconv

  double precision       :: V, tau, taur

  integer :: ig,jg,ng,gmid
  integer, dimension(2) :: gp

  gmid=nint(dble(n1D_fine)/2.d0)
  crit(1,1) = crit(2,1)
  tau=0.d0 
  ng=0
  do ig=1,n1D_fine
    if(ig.eq.gmid) cycle
    gp(1)=ig
    do jg=1,n1D_fine
      if(jg.eq.gmid) cycle
      gp(2)=jg
      ng=ng+1
      if(any(gp.eq.1).or.any(gp.eq.n1D_fine)) cycle
      V = V2D_fine(ng,isurf)
      tau = tau + abs(V)
!     call add_lower_dim(2,isurf,gp,V)
    enddo
  enddo
  tau = tau/(n1D_fine-3)**2
  crit(2,1) = tau
  if(iconv.lt.0) then
    crit(1,1) = tau
    return
  endif
  taur = crit(1,1)
  if(abs(taur/tau-1.d0).lt.thr1_2D) iconv=1
! crit(1,2)=tau
! crit(2,2)=tau*tau
! if(tau*tau.lt.thr2_2D) iconv=2
  return

end subroutine

subroutine chk_conv_3D(isurf,iconv)

  implicit none 

  integer, intent(in)  :: isurf
  integer, intent(out) :: iconv

  double precision       :: V, tau, taur

  integer :: ig,jg,kg,ng,gmid
  integer, dimension(3) :: gp

  gmid=nint(dble(n1D_fine)/2.d0)
  crit(1,1) = crit(2,1)
  tau=0.d0 
  ng=0
  do ig=1,n1D_fine
    if(ig.eq.gmid) cycle
    gp(1)=ig
    do jg=1,n1D_fine
      if(jg.eq.gmid) cycle
      gp(2)=jg
      do kg=1,n1D_fine
        if(kg.eq.gmid) cycle 
        gp(3)=kg
        ng=ng+1
        if(any(gp.eq.1).or.any(gp.eq.n1D_fine)) cycle
        V = V3D_fine(ng,isurf)
        tau = tau + abs(V)
!       call add_lower_dim(3,isurf,gp,V)
      enddo
    enddo
  enddo
  tau = tau/(n1D_fine-3)**3
  crit(2,1) = tau
  if(iconv.lt.0) then
    crit(1,1) = tau
    return
  endif
  taur = crit(1,1)
  if(abs(taur/tau-1.d0).lt.thr1_3D) iconv=1
! if(taur/tau-1.d0.lt.0.d0) iconv=0
! crit(1,2)=tau
! crit(2,2)=tau*tau
! if(tau*tau.lt.thr2_3D) iconv=2
  return

end subroutine

subroutine nmode_eval_pot_nD(nko,np,coord,e,ef,sig,imode)

  implicit none

  integer,          intent(in)    :: nko,np,imode
  double precision, intent(in)    :: coord(nko,np)
  double precision, intent(in)    :: e(np)
  double precision, intent(out)   :: ef(np)
  double precision, intent(out)   :: sig

  double precision :: potfu

  double precision, allocatable, dimension(:) :: den

  integer :: ip,izero

  sig=0.d0
  allocate(den(np))
  den=1.d0
  if(imode.eq.1) den=e
  izero=0
  do ip=1,np
    ef(ip) = potfu(nko,coord(1,ip),ncnd,coeffnD,ipotnD) 
    if(abs(den(ip)).lt.1.d-12) then
      izero=izero+1
      cycle
    endif
    sig = sig + ((e(ip)-ef(ip))/den(ip))**2
  enddo
  deallocate(den)
  sig = sqrt(sig/dble(np-1-izero))
  return

end subroutine

end module
