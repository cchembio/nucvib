module mod_parallel

  implicit none

  integer :: ncpu
  character(len=3) :: cblas

contains

  subroutine get_env_parallel()

    implicit none

    integer :: ilen
    character(len=:), allocatable :: cval

    call get_environment_variable(NAME='BLAS',VALUE=cblas)
    select case(cblas)
      case("REF")
        ncpu=1
      case("OMP")
        call get_environment_variable(NAME='OMP_NUM_THREADS',LENGTH=ilen)
        allocate(character (len=ilen) :: cval)
        call get_environment_variable(NAME='OMP_NUM_THREADS',VALUE=cval)
        read(cval,*) ncpu
      case("MKL")
        call get_environment_variable(NAME='MKL_NUM_THREADS',LENGTH=ilen)
        allocate(character (len=ilen) :: cval)
        call get_environment_variable(NAME='MKL_NUM_THREADS',VALUE=cval)
        read(cval,*) ncpu
    end select

  end subroutine get_env_parallel

end module mod_parallel
