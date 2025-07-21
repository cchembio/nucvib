module mod_exp_dat

  implicit none

  double precision, allocatable, dimension(:,:,:) :: qop
  double precision, allocatable, dimension(:)     :: qexp
  double precision, allocatable, dimension(:,:,:) :: q2op
  double precision, allocatable, dimension(:)     :: q2exp
  double precision, allocatable, dimension(:,:,:) :: qqop
  double precision, allocatable, dimension(:)     :: qqexp

  double precision, allocatable, dimension(:,:,:) :: xop
  double precision, allocatable, dimension(:)     :: xexp
  double precision, allocatable, dimension(:,:,:) :: x2op
  double precision, allocatable, dimension(:)     :: x2exp
  double precision, allocatable, dimension(:,:,:) :: xyop
  double precision, allocatable, dimension(:)     :: xyexp

end module
