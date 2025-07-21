subroutine lapack_dsyev(n,A,m,D,X)
  
  implicit none

  integer, intent(in) :: n
  integer, intent(in) :: m
  double precision, intent(inout) :: A(n,n)
  double precision, intent(inout) :: D(m)
  double precision, intent(inout) :: X(n,m)

  integer :: info,lwork
  double precision :: xwork(1)
  double precision, allocatable :: D_loc(:)
  double precision, allocatable :: A_loc(:,:)
  double precision, allocatable :: work(:)

  allocate(D_loc(n))
  allocate(A_loc(n,n))
  A_loc=A

  call dsyev('V','L',n,A_loc,n,D_loc,xwork,-1,info)
  if(info.ne.0) then
    write(6,*) "ERROR IN DIAG dsyev work querry INFO=",info
    stop
  endif

  lwork=int(xwork(1))
  allocate(work(lwork))

  call dsyev('V','L',n,A_loc,n,D_loc,work,lwork,info)
  if(info.ne.0) then
    write(6,*) "ERROR IN DIAG dsyev diag INFO=",info
    stop
  endif

  D = D_loc(:m)
  X = A_loc(:,:m)

  deallocate(work)
  deallocate(A_loc,D_loc)

  return

END SUBROUTINE lapack_dsyev

subroutine lapack_dsyevd(n,A,m,D,X)
  
  implicit none

  integer, intent(in) :: n
  integer, intent(in) :: m
  double precision, intent(inout) :: A(n,n)
  double precision, intent(inout) :: D(m)
  double precision, intent(inout) :: X(n,m)

  integer :: info,lwork,liwork
  double precision, allocatable :: D_loc(:)
  double precision, allocatable :: A_loc(:,:)
  double precision, allocatable :: work(:)
  integer, allocatable :: iwork(:)

  allocate(D_loc(n))
  allocate(A_loc(n,n))
  A_loc=A

  allocate(work(1))
  allocate(iwork(1))
  call dsyevd('V','L',n,A_loc,n,D_loc,work,-1,iwork,-1,info)
  if(info.ne.0) then
    write(6,*) "ERROR IN DIAG dsyevd work querry INFO=",info
    stop
  endif

  lwork=int(work(1))
  deallocate(work)
  allocate(work(lwork))
  liwork=iwork(1)
  deallocate(iwork)
  allocate(iwork(liwork))

  call dsyevd('V','L',n,A_loc,n,D_loc,work,lwork,iwork,liwork,info)
  if(info.ne.0) then
    write(6,*) "ERROR IN DIAG dsyevd diag INFO=",info
    stop
  endif

  D = D_loc(:m)
  X = A_loc(:,:m)

  deallocate(work,iwork)
  deallocate(A_loc,D_loc)

  return

END SUBROUTINE lapack_dsyevd

subroutine lapack_dsyevr(n,A,m,D,X)
  
  implicit none

  double precision :: tol=1.d-10

  integer, intent(in) :: n
  integer, intent(in) :: m
  double precision, intent(inout) :: A(n,n)
  double precision, intent(inout) :: D(m)
  double precision, intent(inout) :: X(n,m)

  integer :: k
  integer :: info
  integer :: lwork,liwork
  integer :: isuppz(2*m)
  double precision, allocatable :: A_loc(:,:)
  double precision, allocatable :: work(:)
  integer, allocatable :: iwork(:)

  allocate(A_loc(n,n))
  A_loc = A

  allocate(work(1))
  allocate(iwork(1))

  call dsyevr('V','I','L', &
              n,A_loc,n, &
              0.d0,0.d0,1,m,tol, &
              k,D,X,n, &
              isuppz,work,-1,iwork,-1,info)
  if(info.ne.0) then
    write(6,*) "ERROR IN DIAG dsyevr work querry INFO=",info
    stop
  endif

  lwork=int(work(1))
  deallocate(work)
  allocate(work(lwork))
  liwork=iwork(1)
  deallocate(iwork)
  allocate(iwork(liwork))

  call dsyevr('V','I','L', &
              n,A_loc,n, &
              0.d0,0.d0,1,m,tol, &
              k,D,X,n, &
              isuppz,work,lwork,iwork,liwork,info)
  if(info.ne.0) then
    write(6,*) "ERROR IN DIAG dsyevr diag INFO=",info
    stop
  endif

  deallocate(A_loc)
  deallocate(work,iwork)

  return

END SUBROUTINE lapack_dsyevr

subroutine lapack_dsyevx(n,A,m,D,X)
  
  implicit none

  double precision :: tol=1.d-10

  integer, intent(in) :: n
  integer, intent(in) :: m
  double precision, intent(inout) :: A(n,n)
  double precision, intent(inout) :: D(m)
  double precision, intent(inout) :: X(n,m)

  integer :: k
  integer :: info
  integer :: lwork
  integer :: ifail(n)
  double precision, allocatable :: A_loc(:,:)
  double precision, allocatable :: work(:)
  integer :: iwork(5*n)

  allocate(A_loc(n,n))
  A_loc = A

  allocate(work(1))

  call dsyevx('V','I','L', &
              n,A_loc,n, &
              0.d0,0.d0,1,m,tol, &
              k,D,X,n, &
              work,-1,iwork,ifail,info)
  if(info.ne.0) then
    write(6,*) "ERROR IN DIAG dsyevx work querry INFO=",info
    stop
  endif

  lwork=int(work(1))
  deallocate(work)
  allocate(work(lwork))

  call dsyevx('V','I','L', &
              n,A_loc,n, &
              0.d0,0.d0,1,m,tol, &
              k,D,X,n, &
              work,lwork,iwork,ifail,info)
  if(info.ne.0) then
    write(6,*) "ERROR IN DIAG dsyevx diag INFO=",info
    stop
  endif

  deallocate(A_loc)
  deallocate(work)

  return

END SUBROUTINE lapack_dsyevx

