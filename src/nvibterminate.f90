subroutine nvibterminate(info)

  implicit none

  integer, intent(in) :: info
 
  if(info.eq.0) then
    write(6,'(/1x,"NucVib TERMINATED NORMALLY")') 
  else
    write(6,'(/1x,"NucVib TERMINATED WITH ERROR:",I10)') info
  endif
  call exit(info)

end subroutine

