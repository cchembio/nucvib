subroutine diagonalize(n,A,neig,e,x,idiag)

  implicit none

  integer, intent(in) :: n,neig,idiag
  double precision, intent(inout) :: A(n,n)
  double precision, intent(inout) :: E(neig) 
  double precision, intent(inout) :: X(n,neig)

  select case(idiag)
    case(1) 
      call  lapack_dsyev(n,A,neig,E,X) 
    case(2)
      call lapack_dsyevd(n,A,neig,E,X)
    case(3)
      call lapack_dsyevr(n,A,neig,E,X)
    case(4)
      call lapack_dsyevx(n,A,neig,E,X)
  end select
  return

end subroutine

SUBROUTINE DIAG(M,N,A,D,X,IDUMM)
  
  implicit none

  integer, intent(in) :: m,n,idumm
  double precision, intent(inout) :: A(m,n)
  double precision, intent(inout) :: D(n)
  double precision, intent(inout) :: X(m,n)

  integer :: info
  integer :: lwork,liwork
  double precision, allocatable :: work(:)
  integer, allocatable :: iwork(:)

  X=A
  lwork=-1
  liwork=-1
  allocate(iwork(1),work(1))
  call dsyevd('V','U',n,X,n,D,work,lwork,iwork,liwork,info)
  if(info.ne.0) then
    write(0,*) "ERROR IN DIAG dsyev work INFO=",info
    stop
  endif
  lwork=int(work(1))
  liwork=iwork(1)
  deallocate(work,iwork)
  allocate(work(lwork),iwork(liwork));
  call dsyevd('V','U',n,X,n,D,work,lwork,iwork,liwork,info)
  if(info.ne.0) then
    write(0,*) "ERROR IN DIAG dsyev diag INFO=",info
    stop
  endif
  deallocate(work,iwork)
  return

END SUBROUTINE DIAG

