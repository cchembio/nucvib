module mod_pot_dat

  implicit none

  integer :: nc

  double precision :: Eref

  integer,          allocatable, dimension(:,:)   :: pot
  integer,          allocatable, dimension(:)     :: maxpot
  integer,          allocatable, dimension(:)     :: sym
  double precision, allocatable, dimension(:)     :: cv

  integer :: ncr

  integer,          allocatable, dimension(:,:)   :: potr
  double precision, allocatable, dimension(:)     :: cvr

  integer,          allocatable, dimension(:,:,:) :: grid
  double precision, allocatable, dimension(:)     :: Vgrid

end module

