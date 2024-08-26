FUNCTION convert_atlab_to_charge ( catom ) RESULT ( xcharge )

  IMPLICIT NONE
  ! -- Parameters
  integer, parameter :: iat = 20
  character(len=2), dimension(iat) :: cpertable = (/"H ","D ","T ","HE", &
                                                    "LI","BE","B ","C ","N ","O ","F ","NE", &
                                                    "NA","MG","AL","SI","P ","S ","CL","AR" /)
  double precision, dimension(iat) :: pertabzat = (/ 1.d0, 1.d0, 1.d0, 2.d0, & ! H,D,T,He
                                                     3.d0, 4.d0, 5.d0, 6.d0, 7.d0, 8.d0, 9.d0, 10.d0, & !Li,Be,B,C,N,O,F,Ne
                                                    11.d0,12.d0,13.d0,14.d0,15.d0,16.d0,17.d0,180.d0 /) !Na,Mg,Al,Si,P,S,Cl,Ar
  ! -- Argument and result
  CHARACTER( * ), INTENT( IN )     :: catom
  double precision :: xcharge
  ! -- Local variables
  integer :: i, n
 
  n = 0 
  do i=1,iat
    if(catom == cpertable(i)) n=i
  enddo
  if(n.eq.0) then
    write(6,'(A,A2)') "!!! ERROR !!! ELEMENT SYMBOL NOT RECOGNIZED: ",CATOM
    call nvibterminate(i)
  endif
  xcharge=pertabzat(n)
  return

END FUNCTION convert_atlab_to_charge
