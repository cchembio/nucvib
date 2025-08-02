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

integer function nCk(n,k)
! a simple n-choose-k combination calculater

  implicit none

  integer :: n,k

  integer :: i,imax,imin

  nCk=0
  if ( (n.le.0 ) .or. (k.le.0) ) then
     nCk = 0
  else
     if ( n < k ) then
        nCk = 0
     else if ( n == k ) then
        nCk = 1
     else
        imax = max(k,n-k)
        imin = min(k,n-k)
        nCk = 1
        do i = imax+1, n
           nCk = nCk * i
        end do
        do i = 2, imin
           nCk = nCk / i
        end do
     end if
  end if
  return

end function nCk

subroutine phase_convention(nj,ni,A)

  implicit none

  integer,          intent(in)    :: ni,nj
  double precision, intent(inout) :: A(nj,ni)

  integer :: i,jmax

  do i=1,ni
    jmax=maxloc(abs(A(:,i)),1)
    if(A(jmax,i).lt.0.d0) call dscal(nj,-1.d0,A(1,i),1)
  enddo

end subroutine

subroutine matrix_print(n,m,a,f)

  implicit none

  integer,          intent(in) :: n,m
  double precision, intent(in) :: a(n,n)
  double precision, intent(in) :: f
  
  integer :: i,ii,j 

  ii=0
  do
    write(6,'(/1x,8x)',advance='NO') 
    do i=ii+1,min(ii+m,n)
      write(6,'(I6,2x)',advance='NO') i
    enddo
    write(6,*)
    do j=1,n
      write(6,'(1x,I6,2x)',advance='NO') j
      do i=ii+1,min(ii+m,n)
        write(6,'(F8.2)',advance='NO') a(j,i)*f
      enddo
      write(6,*)
    enddo
    ii=ii+m
    if(ii.ge.n) exit
  enddo

end subroutine

subroutine vector_print(n,m,a,f)

  implicit none

  integer,          intent(in) :: n,m
  double precision, intent(in) :: a(n)
  double precision, intent(in) :: f
  
  integer :: i,ii

  ii=0
  do
    write(6,'(/1x,8x)',advance='NO') 
    do i=ii+1,min(ii+m,n)
      write(6,'(I6,2x)',advance='NO') i
    enddo
    write(6,*)
    write(6,'(1x,6x,2x)',advance='NO')  
    do i=ii+1,min(ii+m,n)
      write(6,'(F8.2)',advance='NO') a(i)*f
    enddo
    write(6,*)
    ii=ii+m
    if(ii.ge.n) exit
  enddo

end subroutine

subroutine fcheck(cfile)

  implicit none

  character(len=*), intent(in)  :: cfile

  integer :: istat

  open(unit=11,file=trim(cfile),status='OLD',iostat=istat)
  if(istat.ne.0) then
    write(6,'(1x,"!!!ERROR!!! Opening list based potential file: ",A)') trim(cfile)
    call nvibterminate(99)
  endif   
  close(unit=11)

end subroutine

subroutine fcount(cfile,nlin)

  implicit none

  character(len=*), intent(in)  :: cfile
  integer,          intent(out) :: nlin

  character(len=100) :: ciobuf
  integer :: istat

  open(unit=11,file=trim(cfile),status='OLD',iostat=istat)
  nlin=0
  do 
    read(11,'(A100)',iostat=istat) ciobuf
    if(istat.ne.0) exit
    nlin=nlin+1
  enddo
  close(unit=11)
  return

end subroutine

subroutine transpose_sqmat(n,A)

  implicit none

  integer,          intent(in)    :: n
  double precision, intent(inout) :: A(n,n)  

  integer :: i,j
  double precision, allocatable :: tmp

  do i=1,n-1
    do j=i+1,n
      tmp = A(j,i)
      A(j,i) = A(i,j)
      A(i,j) = tmp
    enddo
  enddo

end subroutine

subroutine status_bar(i, n_steps)
  implicit none
  integer, intent(in) :: i, n_steps
  integer :: curr_percent, n_done, width
  real :: frac
  character(len=100) :: bar
  integer, save :: last_percent = -5

  width = 50
  frac = real(i) / real(n_steps)
  curr_percent = int(frac * 100.0)

  if (curr_percent >= last_percent + 5 .or. curr_percent == 100) then
     n_done = int(frac * width)
     bar = repeat('=', n_done) // repeat(' ', width - n_done)
     write(6,'(A,A,A,A,I3,A)', advance='no') CHAR(13), '[', bar, ']' , curr_percent, '%'
     call flush(6)
     last_percent = curr_percent
  end if
  if(curr_percent == 100) last_percent = -5 ! reset
end subroutine status_bar

subroutine timer(label, mode)
  implicit none
  character(len=*), intent(in) :: label
  character(len=:), allocatable :: plab
  integer, intent(in) :: mode
  real, save :: t_start
  real, save :: t_total=0
  real :: t_now, t_elapsed
  integer :: hours, minutes
  integer :: seconds
  integer :: lenlab

  call cpu_time(t_now)
  if (mode < 0) then
     t_start = t_now
  else if (mode > 0) then
     lenlab=max(len_trim(label)+2,9)
     allocate(character(len=lenlab) :: plab)
     t_elapsed = t_now - t_start
     hours   = int(t_elapsed / 3600.0)
     minutes = int(mod(t_elapsed, 3600.0) / 60.0)
     seconds = int(mod(t_elapsed, 60.0))
     plab= repeat(' ',lenlab-len_trim(label)-2)//trim(label)//': '
     write(6,'(/1x,A, I2.2, ":", I2.2, ":", I2.2, " (", F10.2, " s)")') &
           plab, hours, minutes, seconds, t_elapsed
     t_total = t_total + t_elapsed
     hours   = int(t_total / 3600.0)
     minutes = int(mod(t_total, 3600.0) / 60.0)
     seconds = mod(t_total, 60.0)
     plab= repeat(' ',lenlab-9)//'Runtime: '
     write(6,'(1x,A, I2.2, ":", I2.2, ":", I2.2, " (", F10.2, " s)")') &
           plab, hours, minutes, seconds, t_total
     call flush(6)
     deallocate(plab)
  end if
end subroutine timer

end module
