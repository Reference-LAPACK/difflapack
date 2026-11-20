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
  public :: make_well_separated_sym_dp, make_well_separated_sym_sp
  public :: make_well_separated_herm_cp, make_well_separated_herm_zp
  public :: make_well_separated_packed_dp, make_well_separated_packed_sp
  public :: make_well_separated_packed_cp, make_well_separated_packed_zp
  public :: make_well_separated_banded_dp, make_well_separated_banded_sp
  public :: make_well_separated_banded_cp, make_well_separated_banded_zp
  public :: make_well_separated_tridiag_dp, make_well_separated_tridiag_sp
  public :: make_well_separated_general_dp, make_well_separated_general_sp
  public :: make_well_separated_general_cp, make_well_separated_general_zp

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

    has_tiny_eigengap_real_dp = (min_gap < 1.0d-2 * scale)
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

    has_tiny_eigengap_real_sp = (min_gap < 1.0e-1 * scale)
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

    has_tiny_eigengap_complex_dp = (min_gap < 1.0d-2 * scale)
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

    has_tiny_eigengap_complex_sp = (min_gap < 1.0e-1 * scale)
  end function has_tiny_eigengap_complex_sp

  ! --- Dense symmetric: set diagonal to i, scale off-diagonal ---

  subroutine make_well_separated_sym_dp(a, lda, n, uplo)
    integer, intent(in) :: lda, n
    character, intent(in) :: uplo
    double precision, intent(inout) :: a(lda, n)
    integer :: i, j
    do j = 1, n
      if (uplo == 'L' .or. uplo == 'l') then
        do i = j, n
          if (i == j) then
            a(i, j) = dble(i)
          else
            a(i, j) = a(i, j) * 0.1d0
          end if
        end do
      else
        do i = 1, j
          if (i == j) then
            a(i, j) = dble(i)
          else
            a(i, j) = a(i, j) * 0.1d0
          end if
        end do
      end if
    end do
    do j = 1, n
      do i = j+1, n
        if (uplo == 'L' .or. uplo == 'l') then
          a(j, i) = a(i, j)
        else
          a(i, j) = a(j, i)
        end if
      end do
    end do
  end subroutine

  subroutine make_well_separated_sym_sp(a, lda, n, uplo)
    integer, intent(in) :: lda, n
    character, intent(in) :: uplo
    real, intent(inout) :: a(lda, n)
    integer :: i, j
    do j = 1, n
      if (uplo == 'L' .or. uplo == 'l') then
        do i = j, n
          if (i == j) then
            a(i, j) = real(i)
          else
            a(i, j) = a(i, j) * 0.1
          end if
        end do
      else
        do i = 1, j
          if (i == j) then
            a(i, j) = real(i)
          else
            a(i, j) = a(i, j) * 0.1
          end if
        end do
      end if
    end do
    do j = 1, n
      do i = j+1, n
        if (uplo == 'L' .or. uplo == 'l') then
          a(j, i) = a(i, j)
        else
          a(i, j) = a(j, i)
        end if
      end do
    end do
  end subroutine

  ! --- Dense Hermitian: set diagonal to real(i), scale off-diagonal ---

  subroutine make_well_separated_herm_cp(a, lda, n, uplo)
    integer, intent(in) :: lda, n
    character, intent(in) :: uplo
    complex, intent(inout) :: a(lda, n)
    integer :: i, j
    do j = 1, n
      if (uplo == 'L' .or. uplo == 'l') then
        do i = j, n
          if (i == j) then
            a(i, j) = cmplx(real(i), 0.0)
          else
            a(i, j) = a(i, j) * cmplx(0.1, 0.0)
          end if
        end do
      else
        do i = 1, j
          if (i == j) then
            a(i, j) = cmplx(real(i), 0.0)
          else
            a(i, j) = a(i, j) * cmplx(0.1, 0.0)
          end if
        end do
      end if
    end do
    do j = 1, n
      do i = j+1, n
        if (uplo == 'L' .or. uplo == 'l') then
          a(j, i) = conjg(a(i, j))
        else
          a(i, j) = conjg(a(j, i))
        end if
      end do
    end do
  end subroutine

  subroutine make_well_separated_herm_zp(a, lda, n, uplo)
    integer, intent(in) :: lda, n
    character, intent(in) :: uplo
    complex*16, intent(inout) :: a(lda, n)
    integer :: i, j
    do j = 1, n
      if (uplo == 'L' .or. uplo == 'l') then
        do i = j, n
          if (i == j) then
            a(i, j) = dcmplx(dble(i), 0.0d0)
          else
            a(i, j) = a(i, j) * dcmplx(0.1d0, 0.0d0)
          end if
        end do
      else
        do i = 1, j
          if (i == j) then
            a(i, j) = dcmplx(dble(i), 0.0d0)
          else
            a(i, j) = a(i, j) * dcmplx(0.1d0, 0.0d0)
          end if
        end do
      end if
    end do
    do j = 1, n
      do i = j+1, n
        if (uplo == 'L' .or. uplo == 'l') then
          a(j, i) = dconjg(a(i, j))
        else
          a(i, j) = dconjg(a(j, i))
        end if
      end do
    end do
  end subroutine

  ! --- Packed symmetric: set diagonal to i, scale off-diagonal ---

  subroutine make_well_separated_packed_dp(ap, n, uplo)
    integer, intent(in) :: n
    character, intent(in) :: uplo
    double precision, intent(inout) :: ap(*)
    integer :: i, j, k
    k = 1
    if (uplo == 'U' .or. uplo == 'u') then
      do j = 1, n
        do i = 1, j
          if (i == j) then
            ap(k) = dble(i)
          else
            ap(k) = ap(k) * 0.1d0
          end if
          k = k + 1
        end do
      end do
    else
      do j = 1, n
        do i = j, n
          if (i == j) then
            ap(k) = dble(i)
          else
            ap(k) = ap(k) * 0.1d0
          end if
          k = k + 1
        end do
      end do
    end if
  end subroutine

  subroutine make_well_separated_packed_sp(ap, n, uplo)
    integer, intent(in) :: n
    character, intent(in) :: uplo
    real, intent(inout) :: ap(*)
    integer :: i, j, k
    k = 1
    if (uplo == 'U' .or. uplo == 'u') then
      do j = 1, n
        do i = 1, j
          if (i == j) then
            ap(k) = real(i)
          else
            ap(k) = ap(k) * 0.1
          end if
          k = k + 1
        end do
      end do
    else
      do j = 1, n
        do i = j, n
          if (i == j) then
            ap(k) = real(i)
          else
            ap(k) = ap(k) * 0.1
          end if
          k = k + 1
        end do
      end do
    end if
  end subroutine

  ! --- Packed Hermitian ---

  subroutine make_well_separated_packed_cp(ap, n, uplo)
    integer, intent(in) :: n
    character, intent(in) :: uplo
    complex, intent(inout) :: ap(*)
    integer :: i, j, k
    k = 1
    if (uplo == 'U' .or. uplo == 'u') then
      do j = 1, n
        do i = 1, j
          if (i == j) then
            ap(k) = cmplx(real(i), 0.0)
          else
            ap(k) = ap(k) * cmplx(0.1, 0.0)
          end if
          k = k + 1
        end do
      end do
    else
      do j = 1, n
        do i = j, n
          if (i == j) then
            ap(k) = cmplx(real(i), 0.0)
          else
            ap(k) = ap(k) * cmplx(0.1, 0.0)
          end if
          k = k + 1
        end do
      end do
    end if
  end subroutine

  subroutine make_well_separated_packed_zp(ap, n, uplo)
    integer, intent(in) :: n
    character, intent(in) :: uplo
    complex*16, intent(inout) :: ap(*)
    integer :: i, j, k
    k = 1
    if (uplo == 'U' .or. uplo == 'u') then
      do j = 1, n
        do i = 1, j
          if (i == j) then
            ap(k) = dcmplx(dble(i), 0.0d0)
          else
            ap(k) = ap(k) * dcmplx(0.1d0, 0.0d0)
          end if
          k = k + 1
        end do
      end do
    else
      do j = 1, n
        do i = j, n
          if (i == j) then
            ap(k) = dcmplx(dble(i), 0.0d0)
          else
            ap(k) = ap(k) * dcmplx(0.1d0, 0.0d0)
          end if
          k = k + 1
        end do
      end do
    end if
  end subroutine

  ! --- Banded symmetric: diagonal band to i, off-diagonal bands scaled ---

  subroutine make_well_separated_banded_dp(ab, ldab, n, kd, uplo)
    integer, intent(in) :: ldab, n, kd
    character, intent(in) :: uplo
    double precision, intent(inout) :: ab(ldab, n)
    integer :: j, kr
    if (uplo == 'U' .or. uplo == 'u') then
      do j = 1, n
        ab(kd + 1, j) = dble(j)
        do kr = 1, min(kd, j - 1)
          ab(kd + 1 - kr, j) = ab(kd + 1 - kr, j) * 0.1d0
        end do
      end do
    else
      do j = 1, n
        ab(1, j) = dble(j)
        do kr = 2, min(kd + 1, n - j + 1)
          ab(kr, j) = ab(kr, j) * 0.1d0
        end do
      end do
    end if
  end subroutine

  subroutine make_well_separated_banded_sp(ab, ldab, n, kd, uplo)
    integer, intent(in) :: ldab, n, kd
    character, intent(in) :: uplo
    real, intent(inout) :: ab(ldab, n)
    integer :: j, kr
    if (uplo == 'U' .or. uplo == 'u') then
      do j = 1, n
        ab(kd + 1, j) = real(j)
        do kr = 1, min(kd, j - 1)
          ab(kd + 1 - kr, j) = ab(kd + 1 - kr, j) * 0.1
        end do
      end do
    else
      do j = 1, n
        ab(1, j) = real(j)
        do kr = 2, min(kd + 1, n - j + 1)
          ab(kr, j) = ab(kr, j) * 0.1
        end do
      end do
    end if
  end subroutine

  subroutine make_well_separated_banded_cp(ab, ldab, n, kd, uplo)
    integer, intent(in) :: ldab, n, kd
    character, intent(in) :: uplo
    complex, intent(inout) :: ab(ldab, n)
    integer :: j, kr
    if (uplo == 'U' .or. uplo == 'u') then
      do j = 1, n
        ab(kd + 1, j) = cmplx(real(j), 0.0)
        do kr = 1, min(kd, j - 1)
          ab(kd + 1 - kr, j) = ab(kd + 1 - kr, j) * cmplx(0.1, 0.0)
        end do
      end do
    else
      do j = 1, n
        ab(1, j) = cmplx(real(j), 0.0)
        do kr = 2, min(kd + 1, n - j + 1)
          ab(kr, j) = ab(kr, j) * cmplx(0.1, 0.0)
        end do
      end do
    end if
  end subroutine

  subroutine make_well_separated_banded_zp(ab, ldab, n, kd, uplo)
    integer, intent(in) :: ldab, n, kd
    character, intent(in) :: uplo
    complex*16, intent(inout) :: ab(ldab, n)
    integer :: j, kr
    if (uplo == 'U' .or. uplo == 'u') then
      do j = 1, n
        ab(kd + 1, j) = dcmplx(dble(j), 0.0d0)
        do kr = 1, min(kd, j - 1)
          ab(kd + 1 - kr, j) = ab(kd + 1 - kr, j) * dcmplx(0.1d0, 0.0d0)
        end do
      end do
    else
      do j = 1, n
        ab(1, j) = dcmplx(dble(j), 0.0d0)
        do kr = 2, min(kd + 1, n - j + 1)
          ab(kr, j) = ab(kr, j) * dcmplx(0.1d0, 0.0d0)
        end do
      end do
    end if
  end subroutine

  ! --- Tridiagonal: d(i) = i, scale off-diagonal ---

  subroutine make_well_separated_tridiag_dp(d, e, n)
    integer, intent(in) :: n
    double precision, intent(inout) :: d(n), e(*)
    integer :: i
    do i = 1, n
      d(i) = dble(i)
    end do
    do i = 1, n - 1
      e(i) = e(i) * 0.1d0
    end do
  end subroutine

  subroutine make_well_separated_tridiag_sp(d, e, n)
    integer, intent(in) :: n
    real, intent(inout) :: d(n), e(*)
    integer :: i
    do i = 1, n
      d(i) = real(i)
    end do
    do i = 1, n - 1
      e(i) = e(i) * 0.1
    end do
  end subroutine

  ! --- General (non-symmetric): set diagonal to i, scale off-diagonal ---

  subroutine make_well_separated_general_dp(a, lda, n)
    integer, intent(in) :: lda, n
    double precision, intent(inout) :: a(lda, n)
    integer :: i, j
    do j = 1, n
      do i = 1, n
        if (i == j) then
          a(i, j) = dble(i)
        else
          a(i, j) = a(i, j) * 0.1d0
        end if
      end do
    end do
  end subroutine

  subroutine make_well_separated_general_sp(a, lda, n)
    integer, intent(in) :: lda, n
    real, intent(inout) :: a(lda, n)
    integer :: i, j
    do j = 1, n
      do i = 1, n
        if (i == j) then
          a(i, j) = real(i)
        else
          a(i, j) = a(i, j) * 0.1
        end if
      end do
    end do
  end subroutine

  subroutine make_well_separated_general_cp(a, lda, n)
    integer, intent(in) :: lda, n
    complex, intent(inout) :: a(lda, n)
    integer :: i, j
    do j = 1, n
      do i = 1, n
        if (i == j) then
          a(i, j) = cmplx(real(i), 0.0)
        else
          a(i, j) = a(i, j) * cmplx(0.1, 0.0)
        end if
      end do
    end do
  end subroutine

  subroutine make_well_separated_general_zp(a, lda, n)
    integer, intent(in) :: lda, n
    complex*16, intent(inout) :: a(lda, n)
    integer :: i, j
    do j = 1, n
      do i = 1, n
        if (i == j) then
          a(i, j) = dcmplx(dble(i), 0.0d0)
        else
          a(i, j) = a(i, j) * dcmplx(0.1d0, 0.0d0)
        end if
      end do
    end do
  end subroutine

end module test_precheck_common
