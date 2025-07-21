module mod_eig_dat

  implicit none

  integer :: neig

  double precision :: e0

  double precision, allocatable, dimension(:,:)   :: xk
  double precision, allocatable, dimension(:)     :: ev

  integer,          allocatable, dimension(:,:,:) :: grid_map
 
end module
