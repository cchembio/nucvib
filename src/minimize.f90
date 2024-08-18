subroutine minimize(nko,xyzr,nc,cv,pot)
  
  implicit none
 
  integer, parameter :: itmax=10
  double precision, parameter :: eps=1.d-8
  double precision, parameter :: h=0.001d0

  integer,          intent(in)  :: nko,nc
  integer,          intent(in)  :: pot(nc,nko)
  double precision, intent(in)  :: cv(nc)
  double precision, intent(out) :: xyzr(nko)

  integer :: iter
  integer :: iko,i
 
  double precision :: xyz(nko)
  double precision :: potfu
  double precision :: df,dfg
  double precision :: fst,fn,f(3)

  write(6,'(/1x,A/)') "MINIMUM SEARCH"
  dfg=0.d0
  fst=potfu(nko,xyzr,nc,cv,pot)
  iter=0
  do
    write(6,'(1x,I3,":")',advance='NO') iter
    do iko=1,nko
      write(6,'(f12.6)',advance='NO') xyzr(iko)
    enddo
    do iko=1,nko
      xyz=xyzr
      xyz(iko)=xyz(iko)-H
      do i=1,3 
        f(i)=potfu(nko,xyz,nc,cv,pot)
        xyz(iko)=xyz(iko)+H
      enddo
      df=(f(3)-f(1))*H*0.5d0/(f(1)+f(3)-2*f(2))
      dfg=dfg+abs(df)
      xyzr(iko)=xyzr(iko)-df
    enddo
    fn=potfu(nko,xyzr,nc,cv,pot)
    write(6,'(4F15.10)') fst,fn,fn-fst,dfg  
    fst=fn
    if(dfg.lt.eps) exit
    dfg=0.d0
    iter=iter+1
    if(iter.gt.itmax) exit
!   if(iter.gt.itmax) call error_mini_conv(iter)
  enddo
! write(6,'(1x,I3,":")',advance='NO') iter
! do iko=1,nko
!   write(6,'(f12.6)',advance='NO') xyzr(iko)
! enddo
! write(6,'(2F15.10)') fst,dfg  

end subroutine
