module mod_conversion
! Conversion factors from SI and derived units into atomic units.

  implicit none

  ! Values are based on 2018 CODATA recommendations.
  double precision, parameter :: amu      = 1.66053906660d-27  ! atomic mass constant 1/12 m(12C) = 1 u
  double precision, parameter :: avogad   = 6.02214076d23      ! Avogadro constant
  double precision, parameter :: charge_e = 1.602176634d-19    ! elementary charge
  double precision, PARAMETER :: clight   = 2.99792458d8       ! speed of light
  double precision, PARAMETER :: eps0     = 8.8541878128d-12   ! vacuum electric perimitivity
  double precision, PARAMETER :: jpcal    = 4.184d0            ! J/cal
  double precision, PARAMETER :: mass_e   = 9.1093837015d-31   ! electron mass
  double precision, PARAMETER :: planck   = 6.62607015d-34     ! Planck constant

  double precision :: factm  ! amu -> atomic
  double precision :: factr  ! Bohr -> Ang
  double precision :: facte  ! atomic -> cm-1
  double precision :: factkc ! atomic -> kcal/mol
  double precision :: factkj ! atomic -> kJ/mol
  double precision :: factev ! atomic -> eV

  private :: amu,avogad,charge_e,clight,eps0,jpcal,mass_e,planck
  public  :: factm,factr,facte,factkc,factkj,factev

contains

  subroutine init_conversion()

    implicit none

    double precision :: pi, Hartree

    pi = acos(-1.d0)

    factm = amu / mass_e
    factr = 4.d0 * pi * eps0 * (planck/(2*pi))**2 / (mass_e * charge_e**2) * 1.d10
    Hartree = charge_e**2 / (4.d0 * pi * eps0 * factr/1.d10) 
    facte = hartree / (planck * clight * 1.d2)
    factkc = jpcal / (hartree * avogad) * 1.d3
    factkj = 1.d0 / (hartree * avogad) * 1.d3
    factev = hartree / charge_e

  end subroutine init_conversion

end module
