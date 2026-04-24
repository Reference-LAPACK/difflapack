! Shared ill-conditioning gates for test drivers (forward / vector / reverse).
! Use for explicit SKIP (stop 0). Reverse / reverse_vector drivers align with forward:
! FD/adjoint mismatch and bad LAPACK INFO on perturbed paths also use SKIP + stop 0.
! Named precheck_common.f90 (not test_*.f90) so the Makefile pattern rule does not
! duplicate-compile this file as a test_* driver.
! Forward RNG/setup parity: see forward_setup_common.f90.
module test_precheck_common
  implicit none
  private
  public :: has_tiny_eigengap_real_dp, has_tiny_eigengap_real_sp
  public :: has_tiny_eigengap_complex_dp, has_tiny_eigengap_complex_sp

contains

  logical function has_tiny_eigengap_real_dp(wvals, nvals)
    integer, intent(in) :: nvals
    double precision, intent(in) :: wvals(nvals)
    integer :: i, j
    double precision :: min_gap, scale

    if (nvals <= 1) then
      has_tiny_eigengap_real_dp = .false.
      return
    end if

    scale = 1.0d0
    do i = 1, nvals
      scale = max(scale, abs(wvals(i)))
    end do

    min_gap = huge(1.0d0)
    do i = 1, nvals - 1
      do j = i + 1, nvals
        min_gap = min(min_gap, abs(wvals(i) - wvals(j)))
      end do
    end do

    has_tiny_eigengap_real_dp = (min_gap < 1.0d-10 * scale)
  end function has_tiny_eigengap_real_dp

  logical function has_tiny_eigengap_real_sp(wvals, nvals)
    integer, intent(in) :: nvals
    real, intent(in) :: wvals(nvals)
    integer :: i, j
    real :: min_gap, scale

    if (nvals <= 1) then
      has_tiny_eigengap_real_sp = .false.
      return
    end if

    scale = 1.0
    do i = 1, nvals
      scale = max(scale, abs(wvals(i)))
    end do

    min_gap = huge(1.0)
    do i = 1, nvals - 1
      do j = i + 1, nvals
        min_gap = min(min_gap, abs(wvals(i) - wvals(j)))
      end do
    end do

    has_tiny_eigengap_real_sp = (min_gap < 1.0e-10 * scale)
  end function has_tiny_eigengap_real_sp

  logical function has_tiny_eigengap_complex_dp(lvals, nvals)
    integer, intent(in) :: nvals
    complex*16, intent(in) :: lvals(nvals)
    integer :: i, j
    double precision :: min_gap, scale

    if (nvals <= 1) then
      has_tiny_eigengap_complex_dp = .false.
      return
    end if

    scale = 1.0d0
    do i = 1, nvals
      scale = max(scale, abs(lvals(i)))
    end do

    min_gap = huge(1.0d0)
    do i = 1, nvals - 1
      do j = i + 1, nvals
        min_gap = min(min_gap, abs(lvals(i) - lvals(j)))
      end do
    end do

    has_tiny_eigengap_complex_dp = (min_gap < 1.0d-10 * scale)
  end function has_tiny_eigengap_complex_dp

  logical function has_tiny_eigengap_complex_sp(lvals, nvals)
    integer, intent(in) :: nvals
    complex, intent(in) :: lvals(nvals)
    integer :: i, j
    real :: min_gap, scale

    if (nvals <= 1) then
      has_tiny_eigengap_complex_sp = .false.
      return
    end if

    scale = 1.0
    do i = 1, nvals
      scale = max(scale, abs(lvals(i)))
    end do

    min_gap = huge(1.0)
    do i = 1, nvals - 1
      do j = i + 1, nvals
        min_gap = min(min_gap, abs(lvals(i) - lvals(j)))
      end do
    end do

    has_tiny_eigengap_complex_sp = (min_gap < 1.0e-10 * scale)
  end function has_tiny_eigengap_complex_sp

end module test_precheck_common
