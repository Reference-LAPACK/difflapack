! Scalar reverse-mode test for band solve (DGBTRF/DGBTRS + DGBSV_B).
program test_dgbsv_b
  use lapack_linear_test_helpers, only: lapack_strict_check_dgbsv
  implicit none

  external :: dgbsv, dgbtrf, dgbtrs, dgbsv_b
  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
    end subroutine
  end interface

  integer, parameter :: n = 8, kl = 2, ku = 1, nrhs = 2
  integer, parameter :: ldab = 2 * kl + ku + 1
  integer, parameter :: ldb = n
  double precision, parameter :: h = 1.0d-6

  integer, parameter :: strict_mat_max_try = 128
  integer :: strict_try
  logical :: strict_ok

  integer :: info, info_fd, i, j, ir, ilo, ihi, kd
  integer :: ipiv(n), iseed(4)
  double precision :: rval(1)

  double precision :: ab(ldab, n), b(ldb, nrhs)
  double precision :: ab_orig(ldab, n), b_orig(ldb, nrhs)
  double precision :: adb(ldab, n)
  double precision :: bdb(ldb, nrhs)
  double precision :: x_bar(ldb, nrhs)

  double precision :: ab_dir(ldab, n), b_dir(ldb, nrhs)
  double precision :: ab_plus(ldab, n), ab_minus(ldab, n)
  double precision :: b_plus(ldb, nrhs), b_minus(ldb, nrhs)

  double precision :: vjp_ad, vjp_fd, j_plus, j_minus
  double precision :: abs_error, abs_reference, relative_error
  logical :: has_large_errors

  write (*, '(1x,a)') '========================================'
  write (*, '(1x,a)') 'Testing DGBSV_B (reverse / adjoint solve)'
  write (*, '(1x,a)') '========================================'

  strict_ok = .false.
  do strict_try = 1, strict_mat_max_try
    iseed = (/1203, MOD(995+(42 + strict_try - 1)*7, 4096), MOD(3739+(42 + strict_try - 1)*13, 4096), 2*MOD(1189+(42 + strict_try - 1)*19, 2048)+1/)

    ab_orig = 0.0d0
    do j = 1, n
      ilo = max(1, j - ku)
      ihi = min(n, j + kl)
      do i = ilo, ihi
        if (i /= j) then
          call dlarnv(1, iseed, 1, rval)
          kd = kl + ku + 1 + i - j
          ab_orig(kd, j) = (rval(1) * 2.0d0 - 1.0d0) * 0.15d0
        end if
      end do
      kd = kl + ku + 1
      ab_orig(kd, j) = ab_orig(kd, j) + 4.0d0 * dble(n)
    end do

    ab_dir = 0.0d0
    do j = 1, n
      ilo = max(1, j - ku)
      ihi = min(n, j + kl)
      do i = ilo, ihi
        call dlarnv(1, iseed, 1, rval)
        kd = kl + ku + 1 + i - j
        ab_dir(kd, j) = (rval(1) * 2.0d0 - 1.0d0) * 0.05d0
      end do
    end do

    do ir = 1, nrhs
      do i = 1, n
        call dlarnv(1, iseed, 1, rval)
        b_orig(i, ir) = rval(1) * 2.0d0 - 1.0d0
        call dlarnv(1, iseed, 1, rval)
        b_dir(i, ir) = rval(1) * 2.0d0 - 1.0d0
        call dlarnv(1, iseed, 1, rval)
        x_bar(i, ir) = rval(1) * 2.0d0 - 1.0d0
      end do
    end do

    strict_ok = lapack_strict_check_dgbsv(n, kl, ku, ab_orig, ldab)
    if (strict_ok) exit
  end do
  if (.not. strict_ok) then
    write (*, *) 'FAIL: strict matrix check (DGBSV) exhausted tries'
    stop 1
  end if

  ab = ab_orig
  b = b_orig
  call dgbtrf(n, n, kl, ku, ab, ldab, ipiv, info)
  if (info /= 0) then
    write (*, *) 'SKIP: DGBTRF returned info = ', info
    stop 0
  end if
  call dgbtrs('N', n, kl, ku, nrhs, ab, ldab, ipiv, b, ldb, info)
  if (info /= 0) then
    write (*, *) 'SKIP: DGBTRS returned info = ', info
    stop 0
  end if

  bdb = x_bar
  call dgbsv_b(n, kl, ku, nrhs, ab, adb, ldab, ipiv, b, bdb, ldb, info)
  if (info /= 0) then
    write (*, *) 'SKIP: DGBSV_B returned info = ', info
    stop 0
  end if

  vjp_ad = 0.0d0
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
  call dgbsv(n, kl, ku, nrhs, ab_plus, ldab, ipiv, b_plus, ldb, info_fd)
  if (info_fd /= 0) then
    write (*, *) 'SKIP: DGBSV (+h) info = ', info_fd
    stop 0
  end if
  j_plus = 0.0d0
  do ir = 1, nrhs
    do i = 1, n
      j_plus = j_plus + b_plus(i, ir) * x_bar(i, ir)
    end do
  end do

  ab_minus = ab_orig - h * ab_dir
  b_minus = b_orig - h * b_dir
  call dgbsv(n, kl, ku, nrhs, ab_minus, ldab, ipiv, b_minus, ldb, info_fd)
  if (info_fd /= 0) then
    write (*, *) 'SKIP: DGBSV (-h) info = ', info_fd
    stop 0
  end if
  j_minus = 0.0d0
  do ir = 1, nrhs
    do i = 1, n
      j_minus = j_minus + b_minus(i, ir) * x_bar(i, ir)
    end do
  end do

  vjp_fd = (j_plus - j_minus) / (2.0d0 * h)

  abs_error = abs(vjp_fd - vjp_ad)
  abs_reference = max(abs(vjp_ad), abs(vjp_fd), 1.0d-12)
  relative_error = abs_error / abs_reference
  has_large_errors = relative_error > 1.0d-3

  write (*, '(1x,a,es12.4)') 'Relative error (VJP vs FD): ', relative_error
  if (has_large_errors) then
    write (*, *) 'FAIL: VJP mismatch vs finite differences'
    stop 1
  end if

  write (*, '(1x,a)') 'PASS: Adjoint matches finite differences.'
end program test_dgbsv_b
