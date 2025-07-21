module mod_den_dat

  implicit none

  integer,          parameter :: thr_cnt=20
  double precision, parameter :: thr_dens=0.005d0

  integer :: ndens

  integer :: nat
  double precision, allocatable, dimension(:,:) :: xyz
  character(len=2), allocatable, dimension(:)   :: ztag
  integer,          allocatable, dimension(:)   :: zat
  double precision, allocatable, dimension(:)   :: xlam
  double precision, allocatable, dimension(:,:) :: rcoord
  integer,          allocatable, dimension(:)   :: dstates
  double precision, dimension(2,3) :: cube
  integer,          dimension(3)   :: ngrid
  integer,          dimension(3)   :: isc

  double precision :: dens0,densq,densx

  ! Shape analysis
  double precision :: T(3,3)
  double precision :: Ie(3),Be(3)
  double precision :: Ck(3,3)
  double precision :: P(3)
  integer :: itop
  double precision :: x
  double precision :: a

end module

