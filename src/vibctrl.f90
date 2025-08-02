module mod_vibctrl

  implicit none

  double precision, parameter :: zero=1.d-12

  character(len=100) :: ctitel 
  integer            :: nD
  integer            :: icoord
  integer            :: ipot
  integer            :: imethod
  integer            :: idiag
  integer            :: iunit
  integer            :: iconst
  integer            :: ipatch
  integer            :: iprt
  integer            :: its,conv
  logical            :: lisotrop
  double precision   :: mass,xmass
  double precision   :: efakt,mfakt

  character(len=3), dimension(3) :: cmeth=(/"FBR","DVR","FGH"/)

end module

