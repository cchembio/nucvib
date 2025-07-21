subroutine potproc(nD,xyz,V)

  ! this routine implements a double well potential of the form
  ! V(q) = w*(q-q0)^2 + a/((q-q0)^2 + b^2) corresponding to a harmonic potential with a
  !                                        Lorentzian Hump but expanded about
  !                                        the positive minimum at q0=SQRT(SQRT(A/W)-B**2)

  implicit none

  double precision, parameter :: w =  0.001755652471718
  double precision, parameter :: a =  0.0018536202
  double precision, parameter :: b =  0.1659002345

  integer,          intent(in)  :: nD
  double precision, intent(in)  :: xyz(nD)
  double precision, intent(out) :: V

  integer,          save :: init=0
  double precision, save :: E0
  double precision, save :: q0
  double precision :: q

  if(nD.gt.1) then
    write(6,'(1x,"!!!ERROR!!! Potential only compatible with 1D calculations")') 
    stop
  endif
  if(init.eq.0) then
    init=1
    q0 = SQRT(SQRT(a/w)-b*b)
    E0 = 2*sqrt(a*w)-w*b*b
  endif 
  q = (xyz(1)-q0)
  V = w*q*q + a/(b*b + q*q) - E0
  return

end subroutine
