! Scalar reverse-mode test for band solve (SGBTRF/SGBTRS + SGBSV_B).
program test_sgbsv_b
  use lapack_linear_test_helpers, only: lapack_strict_check_sgbsv
  implicit none

  external :: sgbsv, sgbtrf, sgbtrs, sgbsv_b
  interface
    subroutine slarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      real, intent(out) :: x(*)
    end subroutine
  end interface

  integer, parameter :: n = 8, kl = 2, ku = 1, nrhs = 2
  integer, parameter :: ldab = 2 * kl + ku + 1
  integer, parameter :: ldb = n
  real, parameter :: h = 1.0e-3

  integer, parameter :: strict_mat_max_try = 128
  integer :: strict_try
  logical :: strict_ok

  integer :: info, info_fd, i, j, ir, ilo, ihi, kd
  integer :: ipiv(n), iseed(4)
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

  write (*, '(1x,a)') '========================================'
  write (*, '(1x,a)') 'Testing SGBSV_B (reverse / adjoint solve)'
  write (*, '(1x,a)') '========================================'

  strict_ok = .false.
  do strict_try = 1, strict_mat_max_try
    iseed = (/3274, MOD(4065+(42 + strict_try - 1)*7, 4096), MOD(1167+(42 + strict_try - 1)*13, 4096), 2*MOD(942+(42 + strict_try - 1)*19, 2048)+1/)

    ab_orig = 0.0e0
    do j = 1, n
      ilo = max(1, j - ku)
      ihi = min(n, j + kl)
      do i = ilo, ihi
        if (i /= j) then
          call slarnv(1, iseed, 1, rval)
          kd = kl + ku + 1 + i - j
          ab_orig(kd, j) = (rval(1) * 2.0e0 - 1.0e0) * 0.15e0
        end if
      end do
      kd = kl + ku + 1
      ab_orig(kd, j) = ab_orig(kd, j) + 4.0e0 * real(n)
    end do

    ab_dir = 0.0e0
    do j = 1, n
      ilo = max(1, j - ku)
      ihi = min(n, j + kl)
      do i = ilo, ihi
        call slarnv(1, iseed, 1, rval)
        kd = kl + ku + 1 + i - j
        ab_dir(kd, j) = (rval(1) * 2.0e0 - 1.0e0) * 0.05e0
      end do
    end do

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

    strict_ok = lapack_strict_check_sgbsv(n, kl, ku, ab_orig, ldab)
    if (strict_ok) exit
  end do
  if (.not. strict_ok) then
    write (*, *) 'FAIL: strict matrix check (SGBSV) exhausted tries'
    stop 1
  end if

  ab = ab_orig
  b = b_orig
  call sgbtrf(n, n, kl, ku, ab, ldab, ipiv, info)
  if (info /= 0) then
    write (*, *) 'SKIP: SGBTRF returned info = ', info
    stop 0
  end if
  call sgbtrs('N', n, kl, ku, nrhs, ab, ldab, ipiv, b, ldb, info)
  if (info /= 0) then
    write (*, *) 'SKIP: SGBTRS returned info = ', info
    stop 0
  end if

  bdb = x_bar
  call sgbsv_b(n, kl, ku, nrhs, ab, adb, ldab, ipiv, b, bdb, ldb, info)
  if (info /= 0) then
    write (*, *) 'SKIP: SGBSV_B returned info = ', info
    stop 0
  end if

  vjp_ad = 0.0e0
  do j = 1, n
    ilo = max(1, j - ku)
    ihi = min(n, j + kl)
    do i = ilo, ihi
      kd = kl + ku + 1 + i - j
      vjp_ad = vjp_ad + adb(kd, j) * ab_dir(kd, j)
    end do
  end do
  do ir = 1, nrhs
    do i = 1, n
      vjp_ad = vjp_ad + bdb(i, ir) * b_dir(i, ir)
    end do
  end do

  ab_plus = ab_orig + h * ab_dir
  b_plus = b_orig + h * b_dir
  call sgbsv(n, kl, ku, nrhs, ab_plus, ldab, ipiv, b_plus, ldb, info_fd)
  if (info_fd /= 0) then
    write (*, *) 'SKIP: SGBSV (+h) info = ', info_fd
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
  call sgbsv(n, kl, ku, nrhs, ab_minus, ldab, ipiv, b_minus, ldb, info_fd)
  if (info_fd /= 0) then
    write (*, *) 'SKIP: SGBSV (-h) info = ', info_fd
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
  has_large_errors = (relative_error > 5.0e-3) .or. (relative_error /= relative_error)

  write (*, '(1x,a,es12.4)') 'Relative error (VJP vs FD): ', relative_error
  if (has_large_errors) then
    write (*, *) 'FAIL: VJP mismatch vs finite differences'
    stop 1
  end if

  write (*, '(1x,a)') 'PASS: Adjoint matches finite differences.'
end program test_sgbsv_b
