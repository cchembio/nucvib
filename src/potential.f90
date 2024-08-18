module mod_potential

  implicit none

  integer, allocatable, dimension(:)   :: nu
  integer, allocatable, dimension(:)   :: maxpot
  integer, allocatable, dimension(:,:) :: pot
  double precision, allocatable, dimension(:)     :: cv

end module
