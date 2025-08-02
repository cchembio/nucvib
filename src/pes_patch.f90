module mod_pes_patch
  implicit none
  integer, parameter :: dp = kind(1.0d0)
contains

  subroutine patch_1D_potential(N, Q, V, ichk, imin, imax)
    integer,  intent(in)    :: N
    real(dp), intent(in)    :: Q(N)
    real(dp), intent(inout) :: V(N)
    integer,  intent(in)    :: ichk, imin, imax
    logical, allocatable :: is_bad(:)
    integer :: i, start_idx, end_idx, left, right
    logical :: in_cluster, is_tail
    real(dp) :: Vmin, delta

    allocate(is_bad(N+1))
    is_bad=.false.
    do i = 1, N
      ! Only points with atleasit one coord outside trust are to be checked
      ! For points inside region, the Polyfit should ensure that V > 0 
      if(ichk.eq.0.and.(i.lt.imax.and.i.gt.imin)) cycle
      is_bad(i) = (V(i) < 0.0_dp)
    end do

    in_cluster = .false.
    do i = 1, N+1
      if (i <= N .and. is_bad(i)) then
        if (.not. in_cluster) then
          start_idx = i
          in_cluster = .true.
        end if
      else
        if (in_cluster) then
          end_idx = i - 1
          in_cluster = .false.

          is_tail = (start_idx == 1 .or. end_idx == N)
          if (is_tail) then
            if (start_idx == 1) then
              call patch_tail_right(N, Q, V, start_idx, end_idx)
            else
              call patch_tail_left(N, Q, V, start_idx, end_idx)
            end if
          else
            left = max(1, start_idx - 1)
            right = min(N, end_idx + 1)
            call patch_interior(N, Q, V, start_idx, end_idx, left, right)
          end if
        end if
      end if
    end do

    deallocate(is_bad)
  end subroutine patch_1D_potential

  subroutine patch_tail_right(N, Q, V, i1, i2)
    use mod_conversion, only: facte
    integer,  intent(in)    :: N
    real(dp), intent(in)    :: Q(N)
    real(dp), intent(inout) :: V(N)
    integer,  intent(in)    :: i1, i2
    integer :: i, nfit
    real(dp) :: a, b

    do i = i1, i2
      V(i) = 2*V(i2+1) - V(i)
    end do
  end subroutine patch_tail_right

  subroutine patch_tail_left(N, Q, V, i1, i2)
    use mod_conversion, only: facte
    integer, intent(in)     :: N
    real(dp), intent(in)    :: Q(N)
    real(dp), intent(inout) :: V(N)
    integer, intent(in)     :: i1, i2
    integer :: i, nfit
    real(dp) :: a, b

    do i = i1, i2
      V(i) = 2*V(i1-1) - V(i)
    end do
  end subroutine patch_tail_left

  subroutine patch_interior(N, Q, V, i1, i2, left, right)
    use mod_conversion, only: facte
    integer,  intent(in)    :: N
    real(dp), intent(in)    :: Q(N)
    real(dp), intent(inout) :: V(N)
    integer,  intent(in)    :: i1, i2, left, right
    integer :: i, j, nfit
    real(dp), allocatable :: xfit(:), yfit(:)
    real(dp) :: a, b, c
    real(dp),parameter :: eps=1.0d-6

    allocate(xfit(right-left+1), yfit(right-left+1))
    nfit = 0
    do j = left, right
      if (j < i1 .or. j > i2) then
        nfit = nfit + 1
        xfit(nfit) = Q(j)
        yfit(nfit) = V(j)
      end if
    end do
    if (nfit < 2) then
      deallocate(xfit, yfit)
      return
    end if

    a = (yfit(2)-yfit(1))/(xfit(2)-xfit(1))
    do i = i1, i2
      V(i) = yfit(1) + A * (Q(i) - xfit(1))
    end do

    deallocate(xfit, yfit)
  end subroutine patch_interior

end module mod_pes_patch

