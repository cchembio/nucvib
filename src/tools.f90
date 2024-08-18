module mod_tools

  implicit none

interface vmult
  module procedure vdmult  
  module procedure vsmult  
  module procedure vimult  
end interface
 
contains

subroutine vimult(n,a,b,c)

  implicit none
  
  integer, intent(in)  :: n
  integer, intent(in)  :: a(n)
  integer, intent(in)  :: b(n)
  integer, intent(out) :: c(n)

  integer :: i

  do i=1,n
    c(i)=a(i)*b(i)
  enddo

end subroutine 

subroutine vsmult(n,a,b,c)

  implicit none
  
  integer, intent(in)  :: n
  real,    intent(in)  :: a(n)
  real,    intent(in)  :: b(n)
  real,    intent(out) :: c(n)

  integer :: i

  do i=1,n
    c(i)=a(i)*b(i)
  enddo

end subroutine 

subroutine vdmult(n,a,b,c)

  implicit none
  
  integer,             intent(in)  :: n
  double precision,    intent(in)  :: a(n)
  double precision,    intent(in)  :: b(n)
  double precision,    intent(out) :: c(n)

  integer :: i

  do i=1,n
    c(i)=a(i)*b(i)
  enddo

end subroutine 

subroutine invert(N,A)

  implicit none

  integer, intent(in) :: n
  double precision, intent(inout) :: a(n,n)

  integer :: lwork,info
  integer :: IPIV(N)

  double precision, allocatable :: work(:)

  call dgetrf(N,N,A,N,IPIV,INFO)
  if(info.ne.0) then
    write(6,*) "ERROR IN INVERT dgetrf INFO=",info
    stop
  endif
  allocate(work(1))
  call dgetri(N,A,N,IPIV,WORK,-1,INFO) 
  if(info.ne.0) then
    write(6,*) "ERROR IN INVERT dgetri work INFO=",info
    stop
  endif
  lwork=work(1)
  deallocate(work)
  allocate(work(lwork))
  call dgetri(N,A,N,IPIV,WORK,LWORK,INFO) 
  if(info.ne.0) then
    write(6,*) "ERROR IN INVERT dgetri calc INFO=",info
    stop
  endif
  deallocate(work)
  return

END SUBROUTINE

end module
