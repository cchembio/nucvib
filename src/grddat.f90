module mod_grid_dat

  implicit none

  integer, allocatable, dimension(:) :: ngi
  integer                            :: ng

  double precision, allocatable, dimension(:) :: xmin,xmax,dx,xscale
  double precision                            :: dtau

end module
