module mod_expectation

  implicit none

  double precision, allocatable, dimension(:,:,:) :: qop
  double precision, allocatable, dimension(:)     :: qexp
  double precision, allocatable, dimension(:,:,:) :: q2op
  double precision, allocatable, dimension(:)     :: q2exp
  double precision, allocatable, dimension(:,:,:) :: qqop
  double precision, allocatable, dimension(:)     :: qqexp

  double precision, allocatable, dimension(:,:,:) :: xop
  double precision, allocatable, dimension(:)     :: xexp
  double precision, allocatable, dimension(:,:,:) :: x2op
  double precision, allocatable, dimension(:)     :: x2exp
  double precision, allocatable, dimension(:,:,:) :: xyop
  double precision, allocatable, dimension(:)     :: xyexp

contains

subroutine alloc_qn_operators(nko,nbas)

  implicit none

  integer, intent(in) :: nko,nbas

  allocate(qop(nbas,nbas,nko))
  qop=0.d0
  allocate(qexp(nko))
  qexp=0.d0
  allocate(q2op(nbas,nbas,nko))
  q2op=0.d0
  allocate(q2exp(nko))
  q2exp=0.d0
  allocate(xop(nbas,nbas,nko))
  xop=0.d0
  allocate(xexp(nko))
  xexp=0.d0
  allocate(x2op(nbas,nbas,nko))
  x2op=0.d0
  allocate(x2exp(nko))
  x2exp=0.d0
  if(nko.eq.3) then
    allocate(qqop(nbas,nbas,nko))
    qqop=0.d0
    allocate(qqexp(nko))
    qqexp=0.d0
    allocate(xyop(nbas,nbas,nko))
    xyop=0.d0
    allocate(xyexp(nko))
    xyexp=0.d0
  endif

end subroutine

subroutine build_q_operator_1d(nko,nf1,m1,h1,xq1,xj1,nn,bas,iprt)

  implicit none

  ! coordinate
  integer,          intent(in)  :: nko
  ! basis functions in numerical integration representation
  integer,          intent(in)  :: nf1,m1
  double precision, intent(in)  :: h1(nf1,m1,3)
  double precision, intent(in)  :: xq1(m1)
  double precision, intent(in)  :: xj1(m1)
  ! basis set
  integer,          intent(in)  :: nn
  integer,          intent(in)  :: bas(nko,nn)
  ! print option
  integer,          intent(in)  :: iprt

  integer :: iko
  integer :: i1,n1
  integer :: iu,iv
  integer :: ic
  integer :: icnt
  integer :: ierr

  double precision :: su
  double precision :: ax
  double precision :: y
  double precision :: xq
  double precision :: abc(nn),abd(nn)
 
  iko=1 
  do i1=1,m1
    ! Integration point and weight
    xq=xq1(i1)
    ax=xj1(i1)
    ! set up bra/kets
    do iu=1,nn
      n1=bas(1,iu)
      abc(iu)=h1(n1,i1,1)
      abd(iu)=abc(iu)*ax
    enddo
    ! outer product update of q-operator
    do iu=1,nn
      y=abc(iu)*xq
      do iv=1,iu
        qop(iv,iu,iko)=qop(iv,iu,iko)+y*abd(iv)
        qop(iu,iv,iko)=qop(iv,iu,iko)
      enddo
    enddo
  enddo
  if(iprt.gt.0) then
    write(6,'(/1x,"Q-OPERATOR MATRIX"/)')
    do iu=1,nn
      do iv=1,nn
        write(6,'(F8.2)',advance='NO') qop(iv,iu,1)
      enddo
      write(6,*)
    enddo
  endif
  return

end subroutine

subroutine build_x_operator_1d(nko,ylam,qcoord,nf1,m1,h1,xq1,xj1,nn,bas,iprt)

  implicit none

  ! coordinate
  integer,          intent(in)  :: nko
  double precision, intent(in)  :: ylam(nko)
  double precision, intent(in)  :: qcoord(nko,nko)
  ! basis functions in numerical integration representation
  integer,          intent(in)  :: nf1,m1
  double precision, intent(in)  :: h1(nf1,m1,3)
  double precision, intent(in)  :: xq1(m1)
  double precision, intent(in)  :: xj1(m1)
  ! basis set
  integer,          intent(in)  :: nn
  integer,          intent(in)  :: bas(nko,nn)
  ! print option
  integer,          intent(in)  :: iprt

  integer :: iko,jko,kko
  integer :: i1,n1
  integer :: iu,iv

  double precision :: su
  double precision :: ax
  double precision :: y
  double precision :: xq(nko)
  double precision :: xyz(nko)
  double precision :: abc(nn),abd(nn)

  iko=1 
  do i1=1,m1
    ! Integration point and weight
    xq(1)=xq1(i1)*ylam(1)
    ax=xj1(i1)
    ! coordinate transformation
    do jko=1,nko
      su=0.d0
      do kko=1,nko
        su=su+qcoord(jko,kko)*xq(kko)
      enddo
      xyz(jko)=su
    enddo
    ! set up bra/kets
    do iu=1,nn
      n1=bas(1,iu)
      abc(iu)=h1(n1,i1,1)
      abd(iu)=abc(iu)*ax
    enddo
    ! outer product update of q-operator
    do iu=1,nn
      y=abc(iu)*xyz(1)
      do iv=1,iu
        xop(iv,iu,1)=xop(iv,iu,1)+y*abd(iv)
        xop(iu,iv,1)=xop(iv,iu,1)
      enddo
    enddo
  enddo
  if(iprt.gt.0) then
    write(6,'(/1x,"X-OPERATOR MATRIX"/)')
    do iu=1,nn
      do iv=1,nn
        write(6,'(F8.2)',advance='NO') xop(iv,iu,1)
      enddo
      write(6,*)
    enddo
  endif
  return

end subroutine

subroutine build_q2_operator_1d(nko,nf1,m1,h1,xq1,xj1,nn,bas,iprt)

  implicit none

  ! coordinate
  integer,          intent(in)  :: nko
  ! basis functions in numerical integration representation
  integer,          intent(in)  :: nf1,m1
  double precision, intent(in)  :: h1(nf1,m1,3)
  double precision, intent(in)  :: xq1(m1)
  double precision, intent(in)  :: xj1(m1)
  ! basis set
  integer,          intent(in)  :: nn
  integer,          intent(in)  :: bas(nko,nn)
  ! print option
  integer,          intent(in)  :: iprt

  integer :: iko
  integer :: i1,n1
  integer :: iu,iv
  integer :: ic
  integer :: icnt
  integer :: ierr

  double precision :: su
  double precision :: ax
  double precision :: y
  double precision :: xq
  double precision :: abc(nn),abd(nn)
 
  iko=1 
  do i1=1,m1
    ! Integration point and weight
    xq=xq1(i1)*xq1(i1)
    ax=xj1(i1)
    ! set up bra/kets
    do iu=1,nn
      n1=bas(1,iu)
      abc(iu)=h1(n1,i1,1)
      abd(iu)=abc(iu)*ax
    enddo
    ! outer product update of q-operator
    do iu=1,nn
      y=abc(iu)*xq
      do iv=1,iu
        q2op(iv,iu,iko)=q2op(iv,iu,iko)+y*abd(iv)
        q2op(iu,iv,iko)=q2op(iv,iu,iko)
      enddo
    enddo
  enddo
  if(iprt.gt.0) then
    write(6,'(/1x,"Q**2-OPERATOR MATRIX"/)')
    do iu=1,nn
      do iv=1,nn
        write(6,'(F8.2)',advance='NO') q2op(iv,iu,iko)
      enddo
      write(6,*)
    enddo
  endif
  return

end subroutine

subroutine build_x2_operator_1d(nko,ylam,qcoord,nf1,m1,h1,xq1,xj1,nn,bas,iprt)

  implicit none

  ! coordinate
  integer,          intent(in)  :: nko
  double precision, intent(in)  :: ylam(nko)
  double precision, intent(in)  :: qcoord(nko,nko)
  ! basis functions in numerical integration representation
  integer,          intent(in)  :: nf1,m1
  double precision, intent(in)  :: h1(nf1,m1,3)
  double precision, intent(in)  :: xq1(m1)
  double precision, intent(in)  :: xj1(m1)
  ! basis set
  integer,          intent(in)  :: nn
  integer,          intent(in)  :: bas(nko,nn)
  ! print option
  integer,          intent(in)  :: iprt

  integer :: iko,jko,kko
  integer :: i1,n1
  integer :: iu,iv

  double precision :: su
  double precision :: ax
  double precision :: y
  double precision :: xq(nko)
  double precision :: xyz(nko)
  double precision :: abc(nn),abd(nn)
 
  iko=1 
  do i1=1,m1
    ! Integration point and weight
    xq(1)=xq1(i1)*ylam(1)
    ax=xj1(i1)
    ! coordinate transformation
    do jko=1,nko
      su=0.d0
      do kko=1,nko
        su=su+qcoord(jko,kko)*xq(kko)
      enddo
      xyz(jko)=su
    enddo
    ! set up bra/kets
    do iu=1,nn
      n1=bas(1,iu)
      abc(iu)=h1(n1,i1,1)
      abd(iu)=abc(iu)*ax
    enddo
    ! outer product update of q-operator
    do iu=1,nn
      y=abc(iu)*xyz(1)*xyz(1)
      do iv=1,iu
        x2op(iv,iu,1)=x2op(iv,iu,1)+y*abd(iv)
        x2op(iu,iv,1)=x2op(iv,iu,1)
      enddo
    enddo
  enddo
  if(iprt.gt.0) then
    write(6,'(/1x,"X**2-OPERATOR MATRIX"/)')
    do iu=1,nn
      do iv=1,nn
        write(6,'(F8.2)',advance='NO') x2op(iv,iu,1)
      enddo
      write(6,*)
    enddo
  endif
  return

end subroutine

subroutine build_q_operator_2d(nko,nf1,nf2,m1,m2,h1,xq1,xj1,h2,xq2,xj2,nn,bas,iprt)

  implicit none

  ! coordinate
  integer,          intent(in)  :: nko
  ! basis functions in numerical integration representation
  integer,          intent(in)  :: nf1,m1
  double precision, intent(in)  :: h1(nf1,m1,3)
  double precision, intent(in)  :: xq1(m1)
  double precision, intent(in)  :: xj1(m1)
  integer,          intent(in)  :: nf2,m2
  double precision, intent(in)  :: h2(nf2,m2,3)
  double precision, intent(in)  :: xq2(m2)
  double precision, intent(in)  :: xj2(m2)
  ! basis set
  integer,          intent(in)  :: nn
  integer,          intent(in)  :: bas(nko,nn)
  ! print option
  integer,          intent(in)  :: iprt

  integer :: iko
  integer :: i1,n1
  integer :: i2,n2
  integer :: iu,iv

  double precision :: ax
  double precision :: y
  double precision :: xq
  double precision :: abc(nn),abd(nn)
 
  do iko=1,nko
    do i1=1,m1
      do i2=1,m2
        ! Integration point and weight
        select case (iko)
          case (1)
            xq=xq1(i1)
          case (2)
            xq=xq2(i2)
        end select
        ax=xj1(i1)*xj2(i2)
        ! set up bra/kets
        do iu=1,nn
          n1=bas(1,iu)
          n2=bas(2,iu)
          abc(iu)=h1(n1,i1,1)*h2(n2,i2,1)
          abd(iu)=abc(iu)*ax
        enddo
        ! outer product update of q-operator
        do iu=1,nn
          y=abc(iu)*xq
          do iv=1,iu
            qop(iv,iu,iko)=qop(iv,iu,iko)+y*abd(iv)
            qop(iu,iv,iko)=qop(iv,iu,iko)
          enddo
        enddo
      enddo
    enddo
  enddo
  if(iprt.gt.0) then
    write(6,'(/1x,"Q-OPERATOR MATRIX"/)')
    do iko=1,nko
      write(6,'(1x,"Koordinate ",I1,/1x)') iko
      do iu=1,nn
        do iv=1,nn
          write(6,'(F8.2)',advance='NO') qop(iv,iu,iko)
        enddo
        write(6,*)
      enddo
      write(6,*)
    enddo
  endif
  return

end subroutine

subroutine build_x_operator_2d(nko,ylam,qcoord,nf1,nf2,m1,m2,h1,xq1,xj1,h2,xq2,xj2,nn,bas,iprt)

  implicit none

  ! coordinate
  integer,          intent(in)  :: nko
  double precision, intent(in)  :: ylam(nko)
  double precision, intent(in)  :: qcoord(nko,nko)
  ! basis functions in numerical integration representation
  integer,          intent(in)  :: nf1,m1
  double precision, intent(in)  :: h1(nf1,m1,3)
  double precision, intent(in)  :: xq1(m1)
  double precision, intent(in)  :: xj1(m1)
  integer,          intent(in)  :: nf2,m2
  double precision, intent(in)  :: h2(nf2,m2,3)
  double precision, intent(in)  :: xq2(m2)
  double precision, intent(in)  :: xj2(m2)
  ! basis set
  integer,          intent(in)  :: nn
  integer,          intent(in)  :: bas(nko,nn)
  ! print option
  integer,          intent(in)  :: iprt

  integer :: iko,jko,kko
  integer :: i1,n1
  integer :: i2,n2
  integer :: iu,iv

  double precision :: su
  double precision :: ax
  double precision :: y
  double precision :: xq(nko)
  double precision :: xyz(nko)
  double precision :: abc(nn),abd(nn)
 
  do iko=1,nko
    do i1=1,m1
      do i2=1,m2
        ! Integration point and weight
        xq=0.d0
        select case (iko)
          case (1)
            xq(1)=xq1(i1)*ylam(1)
          case (2)
            xq(2)=xq2(i2)*ylam(2)
        end select
        ax=xj1(i1)*xj2(i2)
        ! coordinate transformation
        do jko=1,nko
          su=0.d0
          do kko=1,nko
            su=su+qcoord(jko,kko)*xq(kko)
          enddo
          xyz(jko)=su
        enddo
        ! set up bra/kets
        do iu=1,nn
          n1=bas(1,iu)
          n2=bas(2,iu)
          abc(iu)=h1(n1,i1,1)*h2(n2,i2,1)
          abd(iu)=abc(iu)*ax
        enddo
        ! outer product update of q-operator
        do iu=1,nn
          y=abc(iu)*xyz(iko)
          do iv=1,iu
            xop(iv,iu,iko)=xop(iv,iu,iko)+y*abd(iv)
            xop(iu,iv,iko)=xop(iv,iu,iko)
          enddo
        enddo
      enddo
    enddo
  enddo
  if(iprt.gt.0) then
    write(6,'(/1x,"X-OPERATOR MATRIX"/)')
    do iko=1,nko
      write(6,'(1x,"Koordinate ",I1,/1x)') iko
      do iu=1,nn
        do iv=1,nn
          write(6,'(F8.2)',advance='NO') xop(iv,iu,iko)
        enddo
        write(6,*)
      enddo
      write(6,*)
    enddo
  endif
  return

end subroutine

subroutine build_q2_operator_2d(nko,nf1,nf2,m1,m2,h1,xq1,xj1,h2,xq2,xj2,nn,bas,iprt)

  implicit none

  ! coordinate
  integer,          intent(in)  :: nko
  ! basis functions in numerical integration representation
  integer,          intent(in)  :: nf1,m1
  double precision, intent(in)  :: h1(nf1,m1,3)
  double precision, intent(in)  :: xq1(m1)
  double precision, intent(in)  :: xj1(m1)
  integer,          intent(in)  :: nf2,m2
  double precision, intent(in)  :: h2(nf2,m2,3)
  double precision, intent(in)  :: xq2(m2)
  double precision, intent(in)  :: xj2(m2)
  ! basis set
  integer,          intent(in)  :: nn
  integer,          intent(in)  :: bas(nko,nn)
  ! print option
  integer,          intent(in)  :: iprt

  integer :: iko
  integer :: i1,n1
  integer :: i2,n2
  integer :: iu,iv

  double precision :: ax
  double precision :: y
  double precision :: xq
  double precision :: abc(nn),abd(nn)
 
  do iko=1,nko
    do i1=1,m1
      do i2=1,m2
        ! Integration point and weight
        select case (iko)
          case (1)
            xq=xq1(i1)*xq1(i1)
          case (2)
            xq=xq2(i2)*xq2(i2)
        end select
        ax=xj1(i1)*xj2(i2)
        ! set up bra/kets
        do iu=1,nn
          n1=bas(1,iu)
          n2=bas(2,iu)
          abc(iu)=h1(n1,i1,1)*h2(n2,i2,1)
          abd(iu)=abc(iu)*ax
        enddo
        ! outer product update of q-operator
        do iu=1,nn
          y=abc(iu)*xq
          do iv=1,iu
            q2op(iv,iu,iko)=q2op(iv,iu,iko)+y*abd(iv)
            q2op(iu,iv,iko)=q2op(iv,iu,iko)
          enddo
        enddo
      enddo
    enddo
  enddo
  if(iprt.gt.0) then
    write(6,'(/1x,"Q**2-OPERATOR MATRIX"/)')
    do iko=1,nko
      write(6,'(1x,"Koordinate ",I1,/1x)') iko
      do iu=1,nn
        do iv=1,nn
          write(6,'(F8.2)',advance='NO') q2op(iv,iu,iko)
        enddo
        write(6,*)
      enddo
      write(6,*)
    enddo
  endif
  return

end subroutine

subroutine build_x2_operator_2d(nko,ylam,qcoord,nf1,nf2,m1,m2,h1,xq1,xj1,h2,xq2,xj2,nn,bas,iprt)

  implicit none

  ! coordinate
  integer,          intent(in)  :: nko
  double precision, intent(in)  :: ylam(nko)
  double precision, intent(in)  :: qcoord(nko,nko)
  ! basis functions in numerical integration representation
  integer,          intent(in)  :: nf1,m1
  double precision, intent(in)  :: h1(nf1,m1,3)
  double precision, intent(in)  :: xq1(m1)
  double precision, intent(in)  :: xj1(m1)
  integer,          intent(in)  :: nf2,m2
  double precision, intent(in)  :: h2(nf2,m2,3)
  double precision, intent(in)  :: xq2(m2)
  double precision, intent(in)  :: xj2(m2)
  ! basis set
  integer,          intent(in)  :: nn
  integer,          intent(in)  :: bas(nko,nn)
  ! print option
  integer,          intent(in)  :: iprt

  integer :: iko,jko,kko
  integer :: i1,n1
  integer :: i2,n2
  integer :: iu,iv

  double precision :: su
  double precision :: ax
  double precision :: y
  double precision :: xq(nko)
  double precision :: xyz(nko)
  double precision :: abc(nn),abd(nn)
 
  do iko=1,nko
    do i1=1,m1
      do i2=1,m2
        ! Integration point and weight
        xq=0.d0
        select case (iko)
          case (1)
            xq(1)=xq1(i1)*ylam(1)
          case (2)
            xq(2)=xq2(i2)*ylam(2)
        end select
        ax=xj1(i1)*xj2(i2)
        ! coordinate transformation
        do jko=1,nko
          su=0.d0
          do kko=1,nko
            su=su+qcoord(jko,kko)*xq(kko)
          enddo
          xyz(jko)=su
        enddo
        ! set up bra/kets
        do iu=1,nn
          n1=bas(1,iu)
          n2=bas(2,iu)
          abc(iu)=h1(n1,i1,1)*h2(n2,i2,1)
          abd(iu)=abc(iu)*ax
        enddo
        ! outer product update of q-operator
        do iu=1,nn
          y=abc(iu)*xyz(iko)*xyz(iko)
          do iv=1,iu
            x2op(iv,iu,iko)=x2op(iv,iu,iko)+y*abd(iv)
            x2op(iu,iv,iko)=x2op(iv,iu,iko)
          enddo
        enddo
      enddo
    enddo
  enddo
  if(iprt.gt.0) then
    write(6,'(/1x,"X**2-OPERATOR MATRIX"/)')
    do iko=1,nko
      write(6,'(1x,"Koordinate ",I1,/1x)') iko
      do iu=1,nn
        do iv=1,nn
          write(6,'(F8.2)',advance='NO') x2op(iv,iu,iko)
        enddo
        write(6,*)
      enddo
      write(6,*)
    enddo
  endif
  return

end subroutine

subroutine build_q_operator_3d(nko,nf1,nf2,nf3,m1,m2,m3, &
                               h1,xq1,xj1,h2,xq2,xj2,h3,xq3,xj3, &
                               nn,bas,iprt)

  implicit none

  ! coordinate
  integer,          intent(in)  :: nko
  ! basis functions in numerical integration representation
  integer,          intent(in)  :: nf1,m1
  double precision, intent(in)  :: h1(nf1,m1,3)
  double precision, intent(in)  :: xq1(m1)
  double precision, intent(in)  :: xj1(m1)
  integer,          intent(in)  :: nf2,m2
  double precision, intent(in)  :: h2(nf2,m2,3)
  double precision, intent(in)  :: xq2(m2)
  double precision, intent(in)  :: xj2(m2)
  integer,          intent(in)  :: nf3,m3
  double precision, intent(in)  :: h3(nf3,m3,3)
  double precision, intent(in)  :: xq3(m3)
  double precision, intent(in)  :: xj3(m3)
  ! basis set
  integer,          intent(in)  :: nn
  integer,          intent(in)  :: bas(nko,nn)
  ! print option
  integer,          intent(in)  :: iprt

  integer :: iko
  integer :: i1,n1
  integer :: i2,n2
  integer :: i3,n3
  integer :: iu,iv

  double precision :: ax
  double precision :: y
  double precision :: xq
  double precision :: abc(nn),abd(nn)
 
  do iko=1,nko
    do i1=1,m1
      do i2=1,m2
        do i3=1,m3
          ! Integration point and weight
          select case (iko)
            case (1)
              xq=xq1(i1)
            case (2)
              xq=xq2(i2)
            case (3)
              xq=xq3(i3)
          end select
          ax=xj1(i1)*xj2(i2)*xj3(i3)
          ! set up bra/kets
          do iu=1,nn
            n1=bas(1,iu)
            n2=bas(2,iu)
            n3=bas(3,iu)
            abc(iu)=h1(n1,i1,1)*h2(n2,i2,1)*h3(n3,i3,1)
            abd(iu)=abc(iu)*ax
          enddo
          ! outer product update of q-operator
          do iu=1,nn
            y=abc(iu)*xq
            do iv=1,iu
              qop(iv,iu,iko)=qop(iv,iu,iko)+y*abd(iv)
              qop(iu,iv,iko)=qop(iv,iu,iko)
            enddo
          enddo
        enddo
      enddo
    enddo
  enddo
  if(iprt.gt.0) then
    write(6,'(/1x,"Q-OPERATOR MATRIX"/)')
    do iko=1,nko
      write(6,'(1x,"Koordinate ",I1,/1x)') iko
      do iu=1,nn
        do iv=1,nn
          write(6,'(F8.2)',advance='NO') qop(iv,iu,iko)
        enddo
        write(6,*)
      enddo
      write(6,*)
    enddo
  endif
  return

end subroutine

subroutine build_x_operator_3d(nko,ylam,qcoord,nf1,nf2,nf3,m1,m2,m3, &
                               h1,xq1,xj1,h2,xq2,xj2,h3,xq3,xj3, &
                               nn,bas,iprt)

  implicit none

  ! coordinate
  integer,          intent(in)  :: nko
  double precision, intent(in)  :: ylam(nko)
  double precision, intent(in)  :: qcoord(nko,nko)
  ! basis functions in numerical integration representation
  integer,          intent(in)  :: nf1,m1
  double precision, intent(in)  :: h1(nf1,m1,3)
  double precision, intent(in)  :: xq1(m1)
  double precision, intent(in)  :: xj1(m1)
  integer,          intent(in)  :: nf2,m2
  double precision, intent(in)  :: h2(nf2,m2,3)
  double precision, intent(in)  :: xq2(m2)
  double precision, intent(in)  :: xj2(m2)
  integer,          intent(in)  :: nf3,m3
  double precision, intent(in)  :: h3(nf3,m3,3)
  double precision, intent(in)  :: xq3(m3)
  double precision, intent(in)  :: xj3(m3)
  ! basis set
  integer,          intent(in)  :: nn
  integer,          intent(in)  :: bas(nko,nn)
  ! print option
  integer,          intent(in)  :: iprt

  integer :: iko,jko,kko
  integer :: i1,n1
  integer :: i2,n2
  integer :: i3,n3
  integer :: iu,iv

  double precision :: su
  double precision :: ax
  double precision :: y
  double precision :: xq(nko)
  double precision :: xyz(nko)
  double precision :: abc(nn),abd(nn)
 
  do iko=1,nko
    do i1=1,m1
      xq(1)=xq1(i1)*ylam(1)
      do i2=1,m2
        xq(2)=xq2(i2)*ylam(2)
        do i3=1,m3
          xq(3)=xq3(i3)*ylam(3)
          ! coordinate transformation
          do jko=1,nko
            su=0.d0
            do kko=1,nko
              su=su+qcoord(jko,kko)*xq(kko)
            enddo
            xyz(jko)=su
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
          ! outer product update of q-operator
          do iu=1,nn
            y=abc(iu)*xyz(iko)
            do iv=1,iu
              xop(iv,iu,iko)=xop(iv,iu,iko)+y*abd(iv)
              xop(iu,iv,iko)=xop(iv,iu,iko)
            enddo
          enddo
        enddo
      enddo
    enddo
  enddo
  if(iprt.gt.0) then
    write(6,'(/1x,"X-OPERATOR MATRIX"/)')
    do iko=1,nko
      write(6,'(1x,"Koordinate ",I1,/1x)') iko
      do iu=1,nn
        do iv=1,nn
          write(6,'(F8.2)',advance='NO') xop(iv,iu,iko)
        enddo
        write(6,*)
      enddo
      write(6,*)
    enddo
  endif
  return

end subroutine

subroutine build_q2_operator_3d(nko,nf1,nf2,nf3,m1,m2,m3, &
                                h1,xq1,xj1,h2,xq2,xj2,h3,xq3,xj3, &
                                nn,bas,iprt)

  implicit none

  ! coordinate
  integer,          intent(in)  :: nko
  ! basis functions in numerical integration representation
  integer,          intent(in)  :: nf1,m1
  double precision, intent(in)  :: h1(nf1,m1,3)
  double precision, intent(in)  :: xq1(m1)
  double precision, intent(in)  :: xj1(m1)
  integer,          intent(in)  :: nf2,m2
  double precision, intent(in)  :: h2(nf2,m2,3)
  double precision, intent(in)  :: xq2(m2)
  double precision, intent(in)  :: xj2(m2)
  integer,          intent(in)  :: nf3,m3
  double precision, intent(in)  :: h3(nf3,m3,3)
  double precision, intent(in)  :: xq3(m3)
  double precision, intent(in)  :: xj3(m3)
  ! basis set
  integer,          intent(in)  :: nn
  integer,          intent(in)  :: bas(nko,nn)
  ! print option
  integer,          intent(in)  :: iprt

  integer :: iko
  integer :: i1,n1
  integer :: i2,n2
  integer :: i3,n3
  integer :: iu,iv

  double precision :: ax
  double precision :: y
  double precision :: xq
  double precision :: abc(nn),abd(nn)
 
  do iko=1,nko
    do i1=1,m1
      do i2=1,m2
        do i3=1,m3
          ! Integration point and weight
          select case (iko)
            case (1)
              xq=xq1(i1)*xq1(i1)
            case (2)
              xq=xq2(i2)*xq2(i2)
            case (3)
              xq=xq3(i3)*xq3(i3)
          end select
          ax=xj1(i1)*xj2(i2)*xj3(i3)
          ! set up bra/kets
          do iu=1,nn
            n1=bas(1,iu)
            n2=bas(2,iu)
            n3=bas(3,iu)
            abc(iu)=h1(n1,i1,1)*h2(n2,i2,1)*h3(n3,i3,1)
            abd(iu)=abc(iu)*ax
          enddo
          ! outer product update of q-operator
          do iu=1,nn
            y=abc(iu)*xq
            do iv=1,iu
              q2op(iv,iu,iko)=q2op(iv,iu,iko)+y*abd(iv)
              q2op(iu,iv,iko)=q2op(iv,iu,iko)
            enddo
          enddo
        enddo
      enddo
    enddo
  enddo
  if(iprt.gt.0) then
    write(6,'(/1x,"Q**2-OPERATOR MATRIX"/)')
    do iko=1,nko
      write(6,'(1x,"Koordinate ",I1,/1x)') iko
      do iu=1,nn
        do iv=1,nn
          write(6,'(F8.2)',advance='NO') q2op(iv,iu,iko)
        enddo
        write(6,*)
      enddo
      write(6,*)
    enddo
  endif
  return

end subroutine

subroutine build_x2_operator_3d(nko,ylam,qcoord,nf1,nf2,nf3,m1,m2,m3, &
                                h1,xq1,xj1,h2,xq2,xj2,h3,xq3,xj3, &
                                nn,bas,iprt)

  implicit none

  ! coordinate
  integer,          intent(in)  :: nko
  double precision, intent(in)  :: ylam(nko)
  double precision, intent(in)  :: qcoord(nko,nko)
  ! basis functions in numerical integration representation
  integer,          intent(in)  :: nf1,m1
  double precision, intent(in)  :: h1(nf1,m1,3)
  double precision, intent(in)  :: xq1(m1)
  double precision, intent(in)  :: xj1(m1)
  integer,          intent(in)  :: nf2,m2
  double precision, intent(in)  :: h2(nf2,m2,3)
  double precision, intent(in)  :: xq2(m2)
  double precision, intent(in)  :: xj2(m2)
  integer,          intent(in)  :: nf3,m3
  double precision, intent(in)  :: h3(nf3,m3,3)
  double precision, intent(in)  :: xq3(m3)
  double precision, intent(in)  :: xj3(m3)
  ! basis set
  integer,          intent(in)  :: nn
  integer,          intent(in)  :: bas(nko,nn)
  ! print option
  integer,          intent(in)  :: iprt

  integer :: iko,jko,kko
  integer :: i1,n1
  integer :: i2,n2
  integer :: i3,n3
  integer :: iu,iv

  double precision :: su
  double precision :: ax
  double precision :: y
  double precision :: xq(nko)
  double precision :: xyz(nko)
  double precision :: abc(nn),abd(nn)
 
  do iko=1,nko
    do i1=1,m1
      xq(1)=xq1(i1)*ylam(1)
      do i2=1,m2
        xq(2)=xq2(i2)*ylam(2)
        do i3=1,m3
          ! Integration point and weight
          xq(3)=xq3(i3)*ylam(3)
          ! coordinate transformation
          do jko=1,nko
            su=0.d0
            do kko=1,nko
              su=su+qcoord(jko,kko)*xq(kko)
            enddo
            xyz(jko)=su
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
          ! outer product update of q-operator
          do iu=1,nn
            y=abc(iu)*xyz(iko)*xyz(iko)
            do iv=1,iu
              x2op(iv,iu,iko)=x2op(iv,iu,iko)+y*abd(iv)
              x2op(iu,iv,iko)=x2op(iv,iu,iko)
            enddo
          enddo
        enddo
      enddo
    enddo
  enddo
  if(iprt.gt.0) then
    write(6,'(/1x,"X**2-OPERATOR MATRIX"/)')
    do iko=1,nko
      write(6,'(1x,"Koordinate ",I1,/1x)') iko
      do iu=1,nn
        do iv=1,nn
          write(6,'(F8.2)',advance='NO') x2op(iv,iu,iko)
        enddo
        write(6,*)
      enddo
      write(6,*)
    enddo
  endif
  return

end subroutine

subroutine build_qq_operator_3d(nko,nf1,nf2,nf3,m1,m2,m3, &
                                h1,xq1,xj1,h2,xq2,xj2,h3,xq3,xj3, &
                                nn,bas,iprt)

  implicit none

  ! coordinate
  integer,          intent(in)  :: nko
  ! basis functions in numerical integration representation
  integer,          intent(in)  :: nf1,m1
  double precision, intent(in)  :: h1(nf1,m1,3)
  double precision, intent(in)  :: xq1(m1)
  double precision, intent(in)  :: xj1(m1)
  integer,          intent(in)  :: nf2,m2
  double precision, intent(in)  :: h2(nf2,m2,3)
  double precision, intent(in)  :: xq2(m2)
  double precision, intent(in)  :: xj2(m2)
  integer,          intent(in)  :: nf3,m3
  double precision, intent(in)  :: h3(nf3,m3,3)
  double precision, intent(in)  :: xq3(m3)
  double precision, intent(in)  :: xj3(m3)
  ! basis set
  integer,          intent(in)  :: nn
  integer,          intent(in)  :: bas(nko,nn)
  ! print option
  integer,          intent(in)  :: iprt

  integer :: iko
  integer :: i1,n1
  integer :: i2,n2
  integer :: i3,n3
  integer :: iu,iv

  double precision :: ax
  double precision :: y
  double precision :: xq
  double precision :: abc(nn),abd(nn)

  ! order is (1,2), (1,3), (2,3) 
  do iko=1,nko
    do i1=1,m1
      do i2=1,m2
        do i3=1,m3
          ! Integration point and weight
          select case (iko)
            case (1)
              xq=xq1(i1)*xq2(i2)
            case (2)
              xq=xq2(i2)*xq3(i3)
            case (3)
              xq=xq2(i2)*xq3(i3)
          end select
          ax=xj1(i1)*xj2(i2)*xj3(i3)
          ! set up bra/kets
          do iu=1,nn
            n1=bas(1,iu)
            n2=bas(2,iu)
            n3=bas(3,iu)
            abc(iu)=h1(n1,i1,1)*h2(n2,i2,1)*h3(n3,i3,1)
            abd(iu)=abc(iu)*ax
          enddo
          ! outer product update of q-operator
          do iu=1,nn
            y=abc(iu)*xq
            do iv=1,iu
              qqop(iv,iu,iko)=qqop(iv,iu,iko)+y*abd(iv)
              qqop(iu,iv,iko)=qqop(iv,iu,iko)
            enddo
          enddo
        enddo
      enddo
    enddo
  enddo
  if(iprt.gt.0) then
    write(6,'(/1x,"QiQj-OPERATOR MATRIX"/)')
    do iko=1,nko
      write(6,'(1x,"Pair       ",I1,/1x)') iko
      do iu=1,nn
        do iv=1,nn
          write(6,'(F8.2)',advance='NO') qqop(iv,iu,iko)
        enddo
        write(6,*)
      enddo
      write(6,*)
    enddo
  endif
  return

end subroutine

subroutine build_xy_operator_3d(nko,ylam,qcoord,nf1,nf2,nf3,m1,m2,m3, &
                                h1,xq1,xj1,h2,xq2,xj2,h3,xq3,xj3, &
                                nn,bas,iprt)

  implicit none

  ! coordinate
  integer,          intent(in)  :: nko
  double precision, intent(in)  :: ylam(nko)
  double precision, intent(in)  :: qcoord(nko,nko)
  ! basis functions in numerical integration representation
  integer,          intent(in)  :: nf1,m1
  double precision, intent(in)  :: h1(nf1,m1,3)
  double precision, intent(in)  :: xq1(m1)
  double precision, intent(in)  :: xj1(m1)
  integer,          intent(in)  :: nf2,m2
  double precision, intent(in)  :: h2(nf2,m2,3)
  double precision, intent(in)  :: xq2(m2)
  double precision, intent(in)  :: xj2(m2)
  integer,          intent(in)  :: nf3,m3
  double precision, intent(in)  :: h3(nf3,m3,3)
  double precision, intent(in)  :: xq3(m3)
  double precision, intent(in)  :: xj3(m3)
  ! basis set
  integer,          intent(in)  :: nn
  integer,          intent(in)  :: bas(nko,nn)
  ! print option
  integer,          intent(in)  :: iprt

  integer :: iko,jko,kko
  integer :: i1,n1
  integer :: i2,n2
  integer :: i3,n3
  integer :: iu,iv

  double precision :: su
  double precision :: ax
  double precision :: xy
  double precision :: y
  double precision :: xq(nko)
  double precision :: xyz(nko)
  double precision :: abc(nn),abd(nn)
 
  do iko=1,nko
    do i1=1,m1
      xq(1)=xq1(i1)*ylam(1)
      do i2=1,m2
        xq(2)=xq2(i2)*ylam(2)
        do i3=1,m3
          ! Integration point and weight
          xq(3)=xq3(i3)*ylam(3)
          ax=xj1(i1)*xj2(i2)*xj3(i3)
          ! coordinate transformation
          do jko=1,nko
            su=0.d0
            do kko=1,nko
              su=su+qcoord(jko,kko)*xq(kko)
            enddo
            xyz(jko)=su
          enddo
          select case (iko)
            case (1)
              xy=xyz(1)*xyz(2)  
            case (2)
              xy=xyz(1)*xyz(3)  
            case (3)
              xy=xyz(2)*xyz(3)  
          end select
          ! set up bra/kets
          do iu=1,nn
            n1=bas(1,iu)
            n2=bas(2,iu)
            n3=bas(3,iu)
            abc(iu)=h1(n1,i1,1)*h2(n2,i2,1)*h3(n3,i3,1)
            abd(iu)=abc(iu)*ax
          enddo
          ! outer product update of q-operator
          do iu=1,nn
            y=abc(iu)*xy
            do iv=1,iu
              xyop(iv,iu,iko)=xyop(iv,iu,iko)+y*abd(iv)
              xyop(iu,iv,iko)=xyop(iv,iu,iko)
            enddo
          enddo
        enddo
      enddo
    enddo
  enddo
  if(iprt.gt.0) then
    write(6,'(/1x,"X*Y-OPERATOR MATRIX"/)')
    do iko=1,nko
      write(6,'(1x,"Pair       ",I1,/1x)') iko
      do iu=1,nn
        do iv=1,nn
          write(6,'(F8.2)',advance='NO') xyop(iv,iu,iko)
        enddo
        write(6,*)
      enddo
      write(6,*)
    enddo
  endif
  return

end subroutine

subroutine eval_q_expect(nko,nbas,wfu)

  implicit none

  integer,          intent(in) :: nko
  integer,          intent(in) :: nbas
  double precision, intent(in) :: wfu(nbas)

  double precision :: su
  double precision :: ddot
  double precision :: tmp(nbas)

  integer :: iko
  integer :: ibas,jbas

  do iko=1,nko
!   write(6,'(1x,"IKO:",I4)') iko
!   write(6,'(1x,"WFU:",10F10.6)') wfu
!   do ibas=1,nbas
!     write(6,'(1x," OP:",20F6.2)') (qop(ibas,jbas,iko),jbas=1,nbas)
!   enddo
    call dgemv('N',nbas,nbas,1.d0,qop(1,1,iko),nbas,wfu,1,0.d0,tmp,1)
!   write(6,'(1x,"TMP:",10F10.6)') tmp
    qexp(iko)=ddot(nbas,wfu,1,tmp,1)
!   su=0.d0
!   do ibas=1,nbas
!     su=su+wfu(ibas)*tmp(ibas)
!     write(6,'(1x,I4,3F10.6)') ibas,wfu(ibas),tmp(ibas),su
!   enddo
!   write(6,'(1x,"<Q>:",F10.6)') qexp(iko)
  enddo

end subroutine

subroutine eval_q2_expect(nko,nbas,wfu)

  implicit none

  integer,          intent(in) :: nko
  integer,          intent(in) :: nbas
  double precision, intent(in) :: wfu(nbas)

  double precision :: ddot
  double precision :: tmp(nbas)

  integer :: iko

  do iko=1,nko
    call dgemv('N',nbas,nbas,1.d0,q2op(1,1,iko),nbas,wfu,1,0.d0,tmp,1)
    q2exp(iko)=ddot(nbas,wfu,1,tmp,1)
  enddo

end subroutine

subroutine eval_qq_expect(nko,nbas,wfu)

  implicit none

  integer,          intent(in) :: nko
  integer,          intent(in) :: nbas
  double precision, intent(in) :: wfu(nbas)

  double precision :: ddot
  double precision :: tmp(nbas)

  integer :: iko

  do iko=1,nko
    call dgemv('N',nbas,nbas,1.d0,qqop(1,1,iko),nbas,wfu,1,0.d0,tmp,1)
    qqexp(iko)=ddot(nbas,wfu,1,tmp,1)
  enddo

end subroutine

subroutine eval_x_expect(nko,nbas,wfu)

  implicit none

  integer,          intent(in) :: nko
  integer,          intent(in) :: nbas
  double precision, intent(in) :: wfu(nbas)

  double precision :: su
  double precision :: ddot
  double precision :: tmp(nbas)

  integer :: iko
  integer :: ibas,jbas

  do iko=1,nko
!   write(6,'(1x,"IKO:",I4)') iko
!   write(6,'(1x,"WFU:",10F10.6)') wfu
!   do ibas=1,nbas
!     write(6,'(1x," OP:",20F6.2)') (xop(ibas,jbas,iko),jbas=1,nbas)
!   enddo
    call dgemv('N',nbas,nbas,1.d0,xop(1,1,iko),nbas,wfu,1,0.d0,tmp,1)
!   write(6,'(1x,"TMP:",10F10.6)') tmp
    xexp(iko)=ddot(nbas,wfu,1,tmp,1)
!   do ibas=1,nbas
!     su=su+wfu(ibas)*tmp(ibas)
!     write(6,'(1x,I4,3F10.6)') ibas,wfu(ibas),tmp(ibas),su
!   enddo
!   write(6,'(1x,"<X>:",F10.6)') xexp(iko)
  enddo

end subroutine

subroutine eval_x2_expect(nko,nbas,wfu)

  implicit none

  integer,          intent(in) :: nko
  integer,          intent(in) :: nbas
  double precision, intent(in) :: wfu(nbas)

  double precision :: ddot
  double precision :: tmp(nbas)

  integer :: iko

  do iko=1,nko
    call dgemv('N',nbas,nbas,1.d0,x2op(1,1,iko),nbas,wfu,1,0.d0,tmp,1)
    x2exp(iko)=ddot(nbas,wfu,1,tmp,1)
  enddo

end subroutine

subroutine eval_xy_expect(nko,nbas,wfu)

  implicit none

  integer,          intent(in) :: nko
  integer,          intent(in) :: nbas
  double precision, intent(in) :: wfu(nbas)

  double precision :: ddot
  double precision :: tmp(nbas)

  integer :: iko

  do iko=1,nko
    call dgemv('N',nbas,nbas,1.d0,xyop(1,1,iko),nbas,wfu,1,0.d0,tmp,1)
    xyexp(iko)=ddot(nbas,wfu,1,tmp,1)
  enddo

end subroutine

subroutine build_q_var(nko,var)

  implicit none

  integer,          intent(in)  :: nko
  double precision, intent(out) :: var(nko)

  integer :: iko,jko

  do iko=1,nko
    var(iko)=q2exp(iko)-qexp(iko)*qexp(iko)
  enddo

end subroutine

subroutine build_q_cov(nko,var,cov)

  implicit none

  integer,          intent(in)  :: nko
  double precision, intent(in)  :: var(nko)
  double precision, intent(out) :: cov(nko,nko)

  integer :: iko,jko,kko,lko

  kko=0
  lko=0
  cov=0.d0
  do iko=1,nko
    do jko=1,nko
      if(iko-jko.lt.0) then
        kko=kko+1
        cov(iko,jko)=qqexp(kko)-qexp(iko)*qexp(jko)
      else if(iko-jko.gt.0) then
        lko=lko+1
        cov(iko,jko)=qqexp(lko)-qexp(iko)*qexp(jko)
      endif
      cov(jko,iko)=cov(iko,jko)
    enddo
  enddo

end subroutine

subroutine build_x_var(nko,var)

  implicit none

  integer,          intent(in)  :: nko
  double precision, intent(out) :: var(nko)

  integer :: iko

  var=0.d0
  do iko=1,nko
    var(iko)=x2exp(iko)-xexp(iko)*xexp(iko)
  enddo

end subroutine

subroutine build_x_cov(nko,var,cov)

  implicit none

  integer,          intent(in)  :: nko
  double precision, intent(in)  :: var(nko)
  double precision, intent(out) :: cov(nko,nko)

  integer :: iko,jko,kko,lko

  kko=0
  lko=0
  cov=0.d0
  do iko=1,nko
    do jko=1,nko
      if(iko-jko.lt.0) then
        kko=kko+1
        cov(iko,jko)=xyexp(kko)-xexp(iko)*xexp(jko)
      else if(iko-jko.gt.0) then
        lko=lko+1
        cov(iko,jko)=xyexp(lko)-xexp(iko)*xexp(jko)
      endif
      cov(jko,iko)=cov(iko,jko)
    enddo
  enddo

end subroutine

subroutine build_cor(nko,var,cov,cor)

  implicit none

  integer,          intent(in)  :: nko
  double precision, intent(in)  :: var(nko)
  double precision, intent(out) :: cov(nko,nko)
  double precision, intent(out) :: cor(nko,nko)

  integer :: iko,jko

  do iko=1,nko
    cov(iko,iko)=var(iko)
  enddo
  cor=0.d0
  do iko=1,nko
    do jko=1,nko
      cor(iko,jko)=cov(iko,jko)/sqrt(var(iko)*var(jko))
    enddo
  enddo

end subroutine

end module
