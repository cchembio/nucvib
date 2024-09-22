module mod_nmode

  implicit none

  integer, allocatable :: min1D(:),ind(:)

  integer, allocatable, dimension(:)            :: n1D
  integer, allocatable, dimension(:,:)          :: co1D
  double precision, allocatable, dimension(:,:) :: V1D
  integer, allocatable, dimension(:)            :: nc1D
  integer, allocatable, dimension(:,:,:)        :: ipot1D
  double precision, allocatable, dimension(:,:) :: coeff1D

  integer, allocatable, dimension(:)            :: n2D
  integer, allocatable, dimension(:,:,:)        :: lab2D
  integer, allocatable, dimension(:,:)          :: co2D
  double precision, allocatable, dimension(:,:) :: V2D
  integer, allocatable, dimension(:)            :: nc2D
  integer, allocatable, dimension(:,:,:)        :: ipot2D
  double precision, allocatable, dimension(:,:) :: coeff2D

  integer, allocatable, dimension(:)            :: n3D
  integer, allocatable, dimension(:,:,:,:)      :: lab3D
  integer, allocatable, dimension(:,:)          :: co3D
  double precision, allocatable, dimension(:,:) :: V3D
  integer, allocatable, dimension(:)            :: nc3D
  integer, allocatable, dimension(:,:,:)        :: ipot3D
  double precision, allocatable, dimension(:,:) :: coeff3D

  integer                                       :: ncnd
  integer, allocatable, dimension(:,:)          :: ipotnD
  double precision, allocatable, dimension(:)   :: coeffnD

contains

subroutine nmode_transform(nko,np,scalko,sym,coord,en,w)

  implicit none

  integer,          intent(in)    :: nko,np
  double precision, intent(in)    :: scalko(nko)
  integer,          intent(inout) :: sym(nko)
  double precision, intent(in)    :: coord(nko,np)
  double precision, intent(in)    :: en(np)
  double precision, intent(in)    :: w(np)

  integer :: iko,jko
  integer :: ip,jp
  integer :: ipmin,ipmax
  integer :: i,j,k,l,a,b,c,d
  integer :: ij,ik,jk,ab,ac,bc
  integer :: ijk,abc
  integer :: istat
  integer :: newsym(nko)
  
  double precision :: V0
  double precision :: su
  double precision :: xmax,xmin
  double precision :: Vi,Vij,Vijk
  double precision :: step(nko)

  ! setup
  write(6,'(/1x,"SETTING UP N-MODE EXPANSION"/)')
  allocate(ind(nko))
  allocate(n1D(nko))
  allocate(min1D(nko))
  ! determine steplengths
  write(6,'(1x,"- Indexing",/1x,"NOTE: N1D INCLUDE ORIGIN FOR EACH COORDINATE",/7x,"DUE TO TECHNICAL REASONS." )') 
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
  write(6,'(/1x,"*** STEPS: ",3F10.4)') step
  ! setup indexing (use step length and min/max in 1D)
  newsym=sym
  do iko=1,nko
    xmin=9.d9
    xmax=-9.d9
    do ip=1,np
      su=0.d0
      do jko=1,nko
        if(jko.eq.iko) cycle
        su=su+abs(coord(jko,ip))
      enddo
      if(su.gt.1.d-6) cycle
      if(coord(iko,ip).gt.xmax) then
        xmax=coord(iko,ip)
        ipmax=ip
      endif
      if(coord(iko,ip).lt.xmin) then
        xmin=coord(iko,ip)
        ipmin=ip
      endif
    enddo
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
  write(6,'(1x,"***** N1D: ",3(3x,I3,4x))') N1D-1
  ip=count((sym-newsym).ne.0)
  if(ip.ne.0) then
    write(6,'(1x,"***** SYM: ",3(3x,I3,4x)," !!!SYMMETRY ADJUSTED!!!")') newsym
    sym=newsym
  endif
  ! check for reference potential V(0)
  V0=0.d0
  do ip=1,np
    su=0.d0
    do i=1,nko
      su=su+abs(coord(i,ip))
    enddo
    if(su.gt.1.d-6) cycle
    V0=en(ip)
  enddo
! if(abs(V0).lt.1.d-9) write(6,'(/1x,"!!! NOTE !!! NO REFERENCE POTENTIAL FOUND. ASSUMING POTENTIAL", &
!                              /13x," ALREADY REFERENCED ACCORDINGLY."/)') 
  write(6,'(1x,"****** V0: ",F16.10)') V0
  ! 1D potential conversion
  write(6,'(/1x,"- 1D potentials"/)')
  write(6,'(1x,"*** DIFFERENCE POTENTIAL DUMPED TO: 1D.pot"/)')
  open(unit=11,file='1D.pot',status='REPLACE')
  allocate(V1D(maxval(n1D),nko))
  allocate(co1D(maxval(n1D),nko))
  V1D=0.d0
  co1D=0
  write(11,'(3F10.4,2F15.10,2F10.4)') 0.d0, 0.d0, 0.d0, en(ip),0.d0, 0.d0
  write(6,'(1x,"           ",9x,"     ",3x,"          ","  ACTUAL","  FORMAL")')
  do i=1,nko
    jp=0
    do ip=1,np
      su=0.d0
      do j=1,nko
        if(j.eq.i) cycle
        su=su+abs(coord(j,ip))
      enddo
      if(su.gt.1.d-6) cycle
      do j=1,nko
        ind(j)=nint(coord(j,ip)/step(j))-min1D(j)+1
      enddo
      Vi=en(ip)-V0
      V1D(ind(i),i)=Vi
      co1D(ind(i),i)=ip
      if(en(ip).gt.1.d-9) write(11,'(3F10.4,2F15.10,2F10.2)') (scalko(j)*coord(j,ip),j=1,nko),en(ip),Vi,Vi*219474.63d0,w(ip)
      if(abs(w(ip)).gt.1.d-9) jp=jp+1
    enddo
    write(6,'(1x,"******* I: ",I3,6x,"   I:",I3"   N1D(I):",2I8)') i,i,jp,n1D(i)-1
  enddo
  close(11)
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
        ab=ab+1
        do k=1,nko
          ind(k)=nint(coord(k,ip)/step(k))-min1D(k)+1
        enddo
        Vij=en(ip)-V0
!       write(6,'(3I5,2x,2F15.10)') ind,V1D(ind(i),i),V1D(ind(j),j)
        Vij=Vij-V1D(ind(i),i)-V1D(ind(j),j)
        lab2D(ind(i),ind(j),ij)=ab
        V2D(ab,ij)=Vij
        co2D(ab,ij)=ip
        write(11,'(3F10.4,2F15.10,2F10.2)') (scalko(k)*coord(k,ip),k=1,nko),en(ip),Vij,Vij*219474.63d0,w(ip)
        if(abs(w(ip)).gt.1.d-9) jp=jp+1
      enddo
      n2D(ij)=ab
      write(6,'(1x,"***** I,J: ",2I3,3x,"  IJ:",I3"  N2D(IJ):",2I8)') i,j,ij,jp,ab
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
    do j=i+1,nko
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
          if(abs(w(ip)).gt.1.d-9) jp=jp+1
        enddo loop2
        n3D(ijk)=abc
        write(6,'(1x,"*** I,J,K: ",3I3," IJK:",I3" N3D(IJK):",2I8)') i,j,k,ijk,jp,abc
      enddo
    enddo
  enddo
  close(11)
  return

end subroutine

subroutine collect_nmode_PES(nko,nd)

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

end subroutine collect_nmode_PES

end module
