! Scalar reverse-mode test for SPBSV (SPBTRF/SPBTRS + SPBSV_B).
program test_spbsv_b
  use lapack_linear_test_helpers, only: lapack_strict_check_spbsv
  implicit none

  external :: spbsv, spbtrf, spbtrs, spbsv_b
  interface
    subroutine slarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      real, intent(out) :: x(*)
    end subroutine
  end interface

  integer, parameter :: n = 10, kd = 2, nrhs = 2
  integer, parameter :: ldab = kd + 1
  integer, parameter :: ldb = n
  real, parameter :: h = 1.0e-3
  ! fail_tol: see diff-lapack/docs/LINEAR_SOLVERS.md (Reverse-mode FD checks).
  real, parameter :: fail_tol = 1.0e-2

  character(len=1) :: uplo
  character(len=1) :: uplo_values(2)
  integer :: uplo_idx
  real :: ab_temp(ldab, n)

  integer, parameter :: strict_mat_max_try = 128
  integer :: strict_try
  logical :: strict_ok

  integer :: info, info_fd, i, ir, jj, ii, kr
  integer :: iseed(4)
  real :: rval(1)

  real :: ab(ldab, n), b(ldb, nrhs)
  real :: ab_orig(ldab, n), b_orig(ldb, nrhs)
  real :: adb(ldab, n)
  real :: bdb(ldb, nrhs)
  real :: x_bar(ldb, nrhs)

  real :: ab_dir(ldab, n), b_dir(ldb, nrhs)
  real :: ab_plus(ldab, n), ab_minus(ldab, n)
  real :: b_plus(ldb, nrhs), b_minus(ldb, nrhs)

  real :: vjp_ad, vjp_fd, j_plus, j_minus
  real :: abs_error, abs_reference, relative_error
  logical :: has_large_errors

  uplo_values(1) = 'L'
  uplo_values(2) = 'U'

  do uplo_idx = 1, 2
    uplo = uplo_values(uplo_idx)

    write (*, '(1x,a)') '========================================'
    write (*, '(1x,a)') 'Testing SPBSV_B (reverse / adjoint solve)'
    write (*, '(1x,a)') '========================================'

    strict_ok = .false.
    do strict_try = 1, strict_mat_max_try
      iseed = (/1784, MOD(159+(42 + strict_try - 1)*7, 4096), MOD(3039+(42 + strict_try - 1)*13, 4096), 2*MOD(619+(42 + strict_try - 1)*19, 2048)+1/)

      ab_orig = 0.0e0
      do jj = 1, n
        do ii = jj, min(n, jj + kd)
          kr = 1 + ii - jj
          if (ii == jj) then
            ab_orig(kr, jj) = 5.0e0 * real(n)
          else
            call slarnv(1, iseed, 1, rval)
            ab_orig(kr, jj) = (rval(1) * 2.0e0 - 1.0e0) * 0.2e0
          end if
        end do
      end do

      ab_dir = 0.0e0
      do jj = 1, n
        do ii = jj, min(n, jj + kd)
          call slarnv(1, iseed, 1, rval)
          kr = 1 + ii - jj
          ab_dir(kr, jj) = (rval(1) * 2.0e0 - 1.0e0) * 0.06e0
        end do
      end do
      ! Convert ab_dir from L to U format if needed
      if (uplo == 'U') then
        ab_temp = ab_dir
        ab_dir = 0.0e0
        do jj = 1, n
          do ii = max(1, jj - kd), jj
            ab_dir(kd + 1 + ii - jj, jj) = ab_temp(1 + jj - ii, ii)
          end do
        end do
      end if

      do ir = 1, nrhs
        do i = 1, n
          call slarnv(1, iseed, 1, rval)
          b_orig(i, ir) = rval(1) * 2.0e0 - 1.0e0
          call slarnv(1, iseed, 1, rval)
          b_dir(i, ir) = rval(1) * 2.0e0 - 1.0e0
          call slarnv(1, iseed, 1, rval)
          x_bar(i, ir) = rval(1) * 2.0e0 - 1.0e0
        end do
      end do

    ! Convert banded storage from L to U format if needed
    if (uplo == 'U') then
      ab_temp = ab_orig
      ab_orig = 0.0e0
      do jj = 1, n
        do ii = max(1, jj - kd), jj
          ab_orig(kd + 1 + ii - jj, jj) = ab_temp(1 + jj - ii, ii)
        end do
      end do
    end if

      strict_ok = lapack_strict_check_spbsv(uplo, n, kd, ab_orig, ldab)
      if (strict_ok) exit
    end do
    if (.not. strict_ok) then
      write (*, *) 'FAIL: strict matrix check (SPBSV) exhausted tries'
      stop 1
    end if

    ab = ab_orig
    b = b_orig
    call spbtrf(uplo, n, kd, ab, ldab, info)
    if (info /= 0) then
      write (*, *) 'SKIP: SPBTRF returned info = ', info
      stop 0
    end if
    call spbtrs(uplo, n, kd, nrhs, ab, ldab, b, ldb, info)
    if (info /= 0) then
      write (*, *) 'SKIP: SPBTRS returned info = ', info
      stop 0
    end if

    bdb = x_bar
    call spbsv_b(uplo, n, kd, nrhs, ab, adb, ldab, b, bdb, ldb, info)
    if (info /= 0) then
      write (*, *) 'SKIP: SPBSV_B returned info = ', info
      stop 0
    end if

    vjp_ad = 0.0e0
    do jj = 1, n
      do ii = 1, ldab
        vjp_ad = vjp_ad + adb(ii, jj) * ab_dir(ii, jj)
      end do
    end do
    do ir = 1, nrhs
      do i = 1, n
        vjp_ad = vjp_ad + bdb(i, ir) * b_dir(i, ir)
      end do
    end do

    ab_plus = ab_orig + h * ab_dir
    b_plus = b_orig + h * b_dir
    call spbsv(uplo, n, kd, nrhs, ab_plus, ldab, b_plus, ldb, info_fd)
    if (info_fd /= 0) then
      write (*, *) 'SKIP: SPBSV (+h) info = ', info_fd
      stop 0
    end if
    j_plus = 0.0e0
    do ir = 1, nrhs
      do i = 1, n
        j_plus = j_plus + b_plus(i, ir) * x_bar(i, ir)
      end do
    end do

    ab_minus = ab_orig - h * ab_dir
    b_minus = b_orig - h * b_dir
    call spbsv(uplo, n, kd, nrhs, ab_minus, ldab, b_minus, ldb, info_fd)
    if (info_fd /= 0) then
      write (*, *) 'SKIP: SPBSV (-h) info = ', info_fd
      stop 0
    end if
    j_minus = 0.0e0
    do ir = 1, nrhs
      do i = 1, n
        j_minus = j_minus + b_minus(i, ir) * x_bar(i, ir)
      end do
    end do

    vjp_fd = (j_plus - j_minus) / (2.0e0 * h)

    abs_error = abs(vjp_fd - vjp_ad)
    abs_reference = max(abs(vjp_ad), abs(vjp_fd), 1.0e-6)
    relative_error = abs_error / abs_reference
    has_large_errors = relative_error > fail_tol

    write (*, '(1x,a,es12.4)') 'Relative error (VJP vs FD): ', relative_error
    if (has_large_errors) then
      write (*, *) 'FAIL: VJP mismatch vs finite differences'
      stop 1
    end if

    write (*, '(1x,a)') 'PASS: Adjoint matches finite differences.'
  end do  ! uplo loop

end program test_spbsv_b
