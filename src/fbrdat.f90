module mod_fbr_dat

  implicit none

  integer, allocatable, dimension(:)   :: nfu
  integer, allocatable, dimension(:)   :: mpu

  integer :: nbas  
  integer, allocatable, dimension(:,:) :: bas

  integer :: maxnfu
  integer :: maxmpu
  double precision, allocatable, dimension(:,:,:,:) :: HOn
  double precision, allocatable, dimension(:,:)     :: xqn
  double precision, allocatable, dimension(:,:)     :: xjn

end module
