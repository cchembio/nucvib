FUNCTION convert_atlab_to_charge ( catom ) RESULT ( xcharge )

  IMPLICIT NONE
  ! -- Parameters
  integer, parameter :: iat = 12
  character(len=2), dimension(iat) :: cpertable = (/"H ","D ","T ","HE","B ","C ","N ","O ","F ","P ","S ", &
                                                    "AR"/)
  double precision, dimension(iat) :: pertabzat = (/ 1.d0, 1.d0, 1.d0, 2.d0, 5.d0,  & ! H,D,T,He,B
                                                     6.d0, 7.d0, 8.d0, 9.d0,  & ! C,N,O,F
                                                    15.d0,16.d0,17.d0         & ! P,S,Ar
                                                   /)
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
