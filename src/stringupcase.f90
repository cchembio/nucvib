FUNCTION StrUpCase ( Input_String, ilen ) RESULT ( Output_String )
  ! -- Parameters
  CHARACTER(LEN=26), PARAMETER :: UPPER_CASE = 'ABCDEFGHIJKLMNOPQRSTUVWXYZ'
  CHARACTER(LEN=26), PARAMETER :: LOWER_CASE = 'abcdefghijklmnopqrstuvwxyz'
  ! -- Argument and result
  INTEGER :: ilen
  CHARACTER(LEN=ilen), INTENT(  IN ) :: Input_String
  CHARACTER(LEN=ilen)                :: Output_String
  ! -- Local variables
  INTEGER :: i, n

  ! -- Copy input string
  Output_String = Input_String
  ! -- Loop over string elements
  DO i = 1, LEN( Output_String )
    ! -- Find location of letter in lower case constant string
    n = INDEX( LOWER_CASE, Output_String( i:i ) )
    ! -- If current substring is a lower case letter, make it upper case
    IF ( n /= 0 ) Output_String( i:i ) = UPPER_CASE( n:n )
  END DO
END FUNCTION StrUpCase

SUBROUTINE xStrUpCase ( ilen, Input_String, Output_String )
  ! -- Parameters
  CHARACTER(LEN=26), PARAMETER :: UPPER_CASE = 'ABCDEFGHIJKLMNOPQRSTUVWXYZ'
  CHARACTER(LEN=26), PARAMETER :: LOWER_CASE = 'abcdefghijklmnopqrstuvwxyz'
  ! -- Argument and result
  INTEGER,             INTENT(  IN ) :: ilen
  CHARACTER(LEN=ilen), INTENT(  IN ) :: Input_String
  CHARACTER(LEN=ilen), INTENT( OUT ) :: Output_String
  ! -- Local variables
  INTEGER :: i, n

  ! -- Copy input string
  Output_String = Input_String
  ! -- Loop over string elements
  DO i = 1, LEN( Output_String )
    ! -- Find location of letter in lower case constant string
    n = INDEX( LOWER_CASE, Output_String( i:i ) )
    ! -- If current substring is a lower case letter, make it upper case
    IF ( n /= 0 ) Output_String( i:i ) = UPPER_CASE( n:n )
  END DO
END SUBROUTINE xStrUpCase

