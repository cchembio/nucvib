double precision function potfu(nk,xyz,nc,cv,ip) result(v)

  implicit none

  integer, intent(in) :: nk,nc
  integer, intent(in) :: ip(nc,nk)

  double precision, intent(in) :: xyz(nk)
  double precision, intent(in) :: cv(nc)

  integer :: ik,ic

  double precision :: term

  v=0.d0
  do ic=1,nc
    term=cv(ic)
    do ik=1,nk
      term=term*xyz(ik)**ip(ic,ik)
    enddo
    v=v+term
  enddo
  return

end function
