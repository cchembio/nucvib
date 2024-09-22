module mod_matrix

  implicit none

  double precision, allocatable, dimension(:,:) :: hmat
  double precision, allocatable, dimension(:,:) :: vmat
  double precision, allocatable, dimension(:,:) :: tmat
  double precision, allocatable, dimension(:,:) :: xk
  double precision, allocatable, dimension(:)   :: ev

contains

subroutine matrel1d(nko,om,ylam,qcoord,nc,coeff,pot, &
                    nf1,m1,h1,xq1,xj1, &
                    nn,bas,iprt)
 
  implicit none

  ! coordinate scaling & definitions
  integer,          intent(in)  :: nko
  double precision, intent(in)  :: om(nko)
  double precision, intent(in)  :: ylam(nko)
  double precision, intent(in)  :: qcoord(nko,nko)
  ! potential definition
  integer,          intent(in)  :: nc
  double precision, intent(in)  :: coeff(nc)
  integer,          intent(in)  :: pot(nko,nc)
  ! basis set in numerical integration representation
  integer,          intent(in)  :: nf1,m1
  double precision, intent(in)  :: h1(nf1,m1,3)
  double precision, intent(in)  :: xq1(m1)
  double precision, intent(in)  :: xj1(m1)
  ! basis set and hamiltonian 
  integer,          intent(in)  :: nn
  integer,          intent(in)  :: bas(nko,nn)
  integer,          intent(in)  :: iprt

  integer :: iko,jko
  integer :: i1,n1
  integer :: iu,iv
  integer :: ic
  integer :: icnt
  integer :: ierr

  double precision :: su
  double precision :: ax
  double precision :: v,vt
  double precision :: psq
  double precision :: y,zz
  double precision :: plam(nko)
  double precision :: xqq(nko)
  double precision :: xyz(nko)
  double precision :: abc(nn),abd(nn)

  do iko=1,nko
    if(abs(om(iko)).gt.1.d-12) then
      plam(iko)=sign(1.d0,om(iko))*1.d0/ylam(iko)**2
    else
      plam(iko)=1.d0
    endif
  enddo
  hmat=0.d0
  tmat=0.d0
  vmat=0.d0
  ierr=0
  icnt=0
  if(iprt.gt.1) write(6,'(/1x,"POTENTIAL ENERGY INTEGRATION"/)') 
  do i1=1,m1
    xqq(1)=xq1(i1)*ylam(1)
    ! coordinate transformation
    do iko=1,nko
      su=0.d0
      do jko=1,nko
        su=su+qcoord(iko,jko)*xqq(jko)
      enddo
      xyz(iko)=su
    enddo
    ! set up bra/kets
    ax=xj1(i1)
    do iu=1,nn
      n1=bas(1,iu)
      abc(iu)=h1(n1,i1,1)
      abd(iu)=abc(iu)*ax
    enddo
    ! evaluate potential
    v=0.d0
    do ic=1,nc
      vt=coeff(ic)
      do iko=1,nko
        vt=vt*xyz(iko)**pot(iko,ic)
      enddo
      v=v+vt
    enddo
    if(iprt.gt.1) then
      icnt=icnt+1
      write(6,'(1x,I8,3F10.5,F15.6)') icnt,xq1(i1),xqq(1),xyz(1:nko),v
    endif
!   if(v.lt.0.d0.and.ierr.eq.0) then
!     ierr=1
!     write(6,'(1x,"!!! WARNING !!! Negative Potential encountered in integration!")')
!     write(6,'(1x,8x,3F10.5,F15.6)') xq1(i1),xqq(1),xyz(1:nko),v
!   endif
    ! outer product update of hamiltonian
    do iu=1,nn
      y=abc(iu)
      n1=bas(1,iu)
      psq=-0.5d0*H1(n1,i1,3)*plam(1)
      zz=psq+y*v
      do iv=1,iu
        hmat(iv,iu)=hmat(iv,iu)+zz*abd(iv)
        hmat(iu,iv)=hmat(iv,iu)
        tmat(iv,iu)=tmat(iv,iu)+psq*abd(iv)
        tmat(iu,iv)=tmat(iv,iu)
        vmat(iv,iu)=vmat(iv,iu)+y*v*abd(iv)
        vmat(iu,iv)=vmat(iv,iu)
      enddo
    enddo
  enddo
  return

end subroutine

subroutine matrel2d(nko,om,ylam,qcoord,nc,coeff,pot, &
                    nf1,nf2,m1,m2,h1,xq1,xj1,h2,xq2,xj2, &
                    nn,bas,iprt)
 
  implicit none

  ! coordinate scaling & definitions
  integer,          intent(in)  :: nko
  double precision, intent(in)  :: om(nko)
  double precision, intent(in)  :: ylam(nko)
  double precision, intent(in)  :: qcoord(nko,nko)
  ! potential definition
  integer,          intent(in)  :: nc
  double precision, intent(in)  :: coeff(nc)
  integer,          intent(in)  :: pot(nko,nc)
  ! basis set in numerical integration representation
  integer,          intent(in)  :: nf1,m1,nf2,m2
  double precision, intent(in)  :: h1(nf1,m1,3)
  double precision, intent(in)  :: xq1(m1)
  double precision, intent(in)  :: xj1(m1)
  double precision, intent(in)  :: h2(nf2,m2,3)
  double precision, intent(in)  :: xq2(m2)
  double precision, intent(in)  :: xj2(m2)
  ! basis set and hamiltonian 
  integer,          intent(in)  :: nn
  integer,          intent(in)  :: bas(nko,nn)
  integer,          intent(in)  :: iprt

  integer :: iko,jko
  integer :: i1,n1,i2,n2
  integer :: iu,iv
  integer :: ic
  integer :: icnt
  integer :: ierr

  double precision :: su
  double precision :: ax
  double precision :: v,vt
  double precision :: y,zz
  double precision :: plam(nko)
  double precision :: xqq(nko)
  double precision :: xyz(nko)
  double precision :: abc(nn),abd(nn)

  do iko=1,nko
    if(om(iko).gt.1.d-12) then
      plam(iko)=1.d0/ylam(iko)**2
    else
      plam(iko)=0.d0
    endif
  enddo
  hmat=0.d0
  icnt=0
  ierr=0
  if(iprt.gt.1) write(6,'(/1x,"POTENTIAL ENERGY INTEGRATION"/)') 
  do i1=1,m1
    xqq(1)=xq1(i1)*ylam(1)
    do i2=1,m2
      xqq(2)=xq2(i2)*ylam(2)
      ! coordinate transformation
      do iko=1,nko
        su=0.d0
        do jko=1,nko
          su=su+qcoord(iko,jko)*xqq(jko)
        enddo
        xyz(iko)=su
      enddo
      ! set up bra/kets
      ax=xj1(i1)*xj2(i2)
      do iu=1,nn
        n1=bas(1,iu)
        n2=bas(2,iu)
        abc(iu)=h1(n1,i1,1)*h2(n2,i2,1)
        abd(iu)=abc(iu)*ax
      enddo
      ! evaluate potential
      v=0.d0
      do ic=1,nc
        vt=coeff(ic)
        do iko=1,nko
          vt=vt*xyz(iko)**pot(iko,ic)
        enddo
        v=v+vt
      enddo
      if(iprt.gt.1) then
        icnt=icnt+1
        write(6,'(1x,I8,6F10.5,F15.6)') icnt,xq1(i1),xq2(i2),xqq(1),xqq(2),xyz(1:nko),v
      endif
!     if(v.lt.0.d0.and.ierr.eq.0) then
!       ierr=1
!       write(6,'(1x,"!!! WARNING !!! Negative Potential encountered in integration!")')
!       write(6,'(1x,8x,6F10.5,F15.6)') xq1(i1),xq2(i2),xqq(1),xqq(2),xyz(1:nko),v
!     endif
      ! outer product update of hamiltonian
      do iu=1,nn
        y=abc(iu)
        n1=bas(1,iu)
        n2=bas(2,iu)
        zz=-0.5d0*(h1(n1,i1,3)*h2(n2,i2,1)*plam(1)+ &
                   h1(n1,i1,1)*h2(n2,i2,3)*plam(2))
        zz=zz+y*v
        do iv=1,iu
          hmat(iv,iu)=hmat(iv,iu)+zz*abd(iv)
          hmat(iu,iv)=hmat(iv,iu)
        enddo
      enddo
    enddo
  enddo
  return

end subroutine

subroutine matrel3d(nko,om,ylam,qcoord,nc,coeff,pot, &
                    nf1,nf2,nf3,m1,m2,m3,h1,xq1,xj1,h2,xq2,xj2,h3,xq3,xj3, &
                    nn,bas,iprt)
 
  implicit none

  ! coordinate scaling & definitions
  integer,          intent(in)  :: nko
  double precision, intent(in)  :: om(nko)
  double precision, intent(in)  :: ylam(nko)
  double precision, intent(in)  :: qcoord(nko,nko)
  ! potential definition
  integer,          intent(in)  :: nc
  double precision, intent(in)  :: coeff(nc)
  integer,          intent(in)  :: pot(nko,nc)
  ! basis set in numerical integration representation
  integer,          intent(in)  :: nf1,m1,nf2,m2,nf3,m3
  double precision, intent(in)  :: h1(nf1,m1,3)
  double precision, intent(in)  :: xq1(m1)
  double precision, intent(in)  :: xj1(m1)
  double precision, intent(in)  :: h2(nf2,m2,3)
  double precision, intent(in)  :: xq2(m2)
  double precision, intent(in)  :: xj2(m2)
  double precision, intent(in)  :: h3(nf3,m3,3)
  double precision, intent(in)  :: xq3(m3)
  double precision, intent(in)  :: xj3(m3)
  ! basis set and hamiltonian 
  integer,          intent(in)  :: nn
  integer,          intent(in)  :: bas(nko,nn)
  integer,          intent(in)  :: iprt

  integer :: iko,jko,kko,lko
  integer :: i1,n1,i2,n2,i3,n3
  integer :: ij,ijk
  integer :: iu,iv
  integer :: ic
  integer :: icnt
  integer :: ierr

  double precision :: su
  double precision :: ax
  double precision :: v,vt
  double precision :: y,zz
  double precision :: plam(nko)
  double precision :: xqq(nko)
  double precision :: xyz(nko)
  double precision :: abc(nn),abd(nn)
  
  double precision :: v1d(3)
  double precision :: v2d(3)
  double precision :: v3d

  do iko=1,nko
    if(om(iko).gt.1.d-12) then
      plam(iko)=1.d0/ylam(iko)**2
    else
      plam(iko)=0.d0
    endif
  enddo
  hmat=0.d0
  ierr=0
  icnt=0
  if(iprt.gt.1) write(6,'(/1x,"POTENTIAL ENERGY INTEGRATION"/)') 
  do i1=1,m1
    xqq(1)=xq1(i1)*ylam(1)
    do i2=1,m2
      xqq(2)=xq2(i2)*ylam(2)
      do i3=1,m3
        xqq(3)=xq3(i3)*ylam(3)
        ! coordinate transformation
        do iko=1,nko
          su=0.d0
          do jko=1,nko
            su=su+qcoord(iko,jko)*xqq(jko)
          enddo
          xyz(iko)=su
        enddo
        ! set up bra/kets
        ax=xj1(i1)*xj2(i2)*xj3(i3)
        do iu=1,nn
          n1=bas(1,iu)
          n2=bas(2,iu)
          n3=bas(3,iu)
          abc(iu)=h1(n1,i1,1)*h2(n2,i2,1)*h3(n3,i3,1)
          abd(iu)=abc(iu)*ax
        enddo
        ! evaluate potential
        v=0.d0
        do ic=1,nc
          vt=coeff(ic)
          do iko=1,nko
            vt=vt*xyz(iko)**pot(iko,ic)
          enddo
          v=v+vt
        enddo
        if(iprt.gt.1) then
          icnt=icnt+1
          write(6,'(1x,I8,9F10.5,F15.6)') icnt,xq1(i1),xq2(i2),xq3(i3),xqq(1),xqq(2),xqq(3),xyz(1:nko),v
        endif
        if(v.lt.0.d0.and.iprt.ge.1.and.ierr.eq.0) then
          ierr=1
          write(6,'(/1x,"!!! WARNING !!! Negative Potential encountered in integration!")')
          write(6,'(1x,8x,9F10.5,F15.6/)') xq1(i1),xq2(i2),xq3(i3),xqq(1),xqq(2),xqq(3),xyz(1:nko),v
          ! analyze energy components
          v1d=0.d0 
          do iko=1,nko
            do ic=1,nc
              if(pot(iko,ic).eq.0.or.sum(pot(:,ic))-pot(iko,ic).ne.0) cycle
              vt=coeff(ic)
              do jko=1,nko
                vt=vt*xyz(jko)**pot(jko,ic)
              enddo
              v1d(iko)=v1d(iko)+vt
            enddo
          enddo
          v2d=0.d0
          ij=0
          do iko=1,nko-1
            do jko=iko+1,nko
              ij=ij+1
              do ic=1,nc
                if(pot(iko,ic).eq.0.or.pot(jko,ic).eq.0.or.sum(pot(:,ic))-pot(iko,ic)-pot(jko,ic).ne.0) cycle
                vt=coeff(ic)
                do kko=1,nko
                  vt=vt*xyz(kko)**pot(kko,ic)
                enddo
                v2d(ij)=v2d(ij)+vt
              enddo
            enddo
          enddo
          v3d=0.d0
          do iko=1,nko-2
            do jko=iko+1,nko-1
              do kko=jko+1,nko
                do ic=1,nc
                  if(pot(iko,ic).eq.0.or.pot(jko,ic).eq.0.or.pot(kko,ic).eq.0) cycle
                  vt=coeff(ic)
                  do lko=1,nko
                    vt=vt*xyz(lko)**pot(lko,ic)
                  enddo
                  v3d=v3d+vt
                enddo
              enddo
            enddo
          enddo
          write(6,'(1x,"V1D:",4F15.6)') v1d,sum(v1d) 
          write(6,'(1x,"V2D:",4F15.6)') v2d,sum(v2d) 
          write(6,'(1x,"V3D:",45x,F15.6/)') v3d 
          write(6,'(1x,"  V:",45x,F15.6/)') sum(v1d)+sum(v2d)+v3d 
        endif
        ! outer product update of hamiltonian
        do iu=1,nn
          y=abc(iu)
          n1=bas(1,iu)
          n2=bas(2,iu)
          n3=bas(3,iu)
          zz=-0.5d0*(h1(n1,i1,3)*h2(n2,i2,1)*h3(n3,i3,1)*plam(1)+ &
                     h1(n1,i1,1)*h2(n2,i2,3)*h3(n3,i3,1)*plam(2)+ &
                     h1(n1,i1,1)*h2(n2,i2,1)*h3(n3,i3,3)*plam(3))
          zz=zz+y*v
          do iv=1,iu
            hmat(iv,iu)=hmat(iv,iu)+zz*abd(iv)
            hmat(iu,iv)=hmat(iv,iu)
          enddo
        enddo
      enddo
    enddo
  enddo
  return

end subroutine

end module
