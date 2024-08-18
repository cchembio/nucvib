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
