! Conversion factors from SI and derived units into atomic units.
! Values are based on 2022 CODATA recommendations.
module mod_conversion

  implicit none

  double precision, parameter :: factm=1822.888486282760275d0 ! amu -> atomic
  double precision, parameter :: factr=0.529177210544d0       ! Bohr -> Ang
  double precision, parameter :: facte=219474.63136314d0      ! atomic -> cm-1
  double precision, PARAMETER :: factkc=627.50947406289746d0  ! atomic -> kcal/mol
  double precision, PARAMETER :: factkj=2625.49963947916297d0 ! atomic -> kJ/mol
  double precision, PARAMETER :: factev=27.211386245981d0     ! atomic -> eV

end module
