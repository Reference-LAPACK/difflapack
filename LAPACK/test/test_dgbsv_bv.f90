! Vector reverse-mode test for DGBSV_BV vs DGBSV_B and FD.
program test_dgbsv_bv
  use lapack_linear_test_helpers, only: lapack_strict_check_dgbsv
  implicit none

  integer, parameter :: n = 8, kl = 2, ku = 1, nrhs = 2, ndir = 3
  integer, parameter :: ldab = 2 * kl + ku + 1
  integer, parameter :: ldb = n
  double precision, parameter :: h = 1.0d-6
  double precision, parameter :: fail_tol = 1.0d-3

  integer, parameter :: strict_mat_max_try = 128
  integer :: strict_try
  logical :: strict_ok

  external :: dgbsv, dgbtrf, dgbtrs, dgbsv_b, dgbsv_bv
  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
    end subroutine
  end interface

  integer :: info, info_fd, i, j, ir, idir, ilo, ihi, kd
  integer :: ipiv(n), iseed(4)
  double precision :: rval(1)

  double precision :: ab(ldab, n), b(ldb, nrhs)
  double precision :: ab_orig(ldab, n), b_orig(ldb, nrhs)
  double precision :: adb_bv(ndir, ldab, n), adb_ref(ndir, ldab, n)
  double precision :: adb_tmp(ldab, n)
  double precision :: b_wrk(ldb, nrhs)
  double precision :: bdb(ndir, ldb, nrhs)
  double precision :: x_bar(ndir, ldb, nrhs)

  double precision :: ab_dir(ldab, n), b_dir(ldb, nrhs)
  double precision :: ab_plus(ldab, n), ab_minus(ldab, n)
  double precision :: b_plus(ldb, nrhs), b_minus(ldb, nrhs)

  double precision :: vjp_ad, vjp_fd, j_plus, j_minus
  double precision :: abs_error, abs_reference, relative_error
  double precision :: err_ab, err_b, max_err_ab, max_err_fd
  logical :: suite_ok

  write (*, '(1x,a)') '========================================'
  write (*, '(1x,a)') 'Testing DGBSV_BV (vector reverse)'
  write (*, '(1x,a)') '========================================'

  strict_ok = .false.
  do strict_try = 1, strict_mat_max_try
    iseed = (/413, MOD(446+(42 + strict_try - 1)*7, 4096), MOD(2028+(42 + strict_try - 1)*13, 4096), 2*MOD(1846+(42 + strict_try - 1)*19, 2048)+1/)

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

    do ir = 1, nrhs
      do i = 1, n
        call dlarnv(1, iseed, 1, rval)
        b_orig(i, ir) = rval(1) * 2.0d0 - 1.0d0
      end do
    end do

    do idir = 1, ndir
      do ir = 1, nrhs
        do i = 1, n
          call dlarnv(1, iseed, 1, rval)
          x_bar(idir, i, ir) = rval(1) * 2.0d0 - 1.0d0
        end do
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

  suite_ok = .true.

  bdb = x_bar
  call dgbsv_bv(n, kl, ku, nrhs, ab, adb_bv, ldab, ipiv, b, bdb, ldb, info, ndir)
  if (info /= 0) then
    write (*, *) 'FAIL: DGBSV_BV returned info = ', info
    stop 1
  end if

  max_err_ab = 0.0d0
  do idir = 1, ndir
    b_wrk(:, :) = x_bar(idir, :, :)
    adb_tmp(:, :) = adb_ref(idir, :, :)
    call dgbsv_b(n, kl, ku, nrhs, ab, adb_tmp, ldab, ipiv, b, b_wrk, ldb, info)
    adb_ref(idir, :, :) = adb_tmp(:, :)
    if (info /= 0) then
      write (*, *) 'FAIL: DGBSV_B ref info = ', info
      stop 1
    end if
    err_ab = 0.0d0
    err_b = 0.0d0
    do j = 1, n
      ilo = max(1, j - ku)
      ihi = min(n, j + kl)
      do i = ilo, ihi
        kd = kl + ku + 1 + i - j
        err_ab = max(err_ab, abs(adb_bv(idir, kd, j) - adb_ref(idir, kd, j)))
      end do
    end do
    do ir = 1, nrhs
      do i = 1, n
        err_b = max(err_b, abs(bdb(idir, i, ir) - b_wrk(i, ir)))
      end do
    end do
    max_err_ab = max(max_err_ab, err_ab, err_b)
  end do

  write (*, '(1x,a,es12.4)') 'Max |BV - scalar B| (A_bar and B_bar): ', max_err_ab
  if (max_err_ab > fail_tol) then
    write (*, *) 'FAIL: DGBSV_BV does not match DGBSV_B per direction'
    suite_ok = .false.
  end if

  max_err_fd = 0.0d0
  do idir = 1, ndir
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
        b_dir(i, ir) = rval(1) * 2.0d0 - 1.0d0
      end do
    end do

    bdb(idir, :, :) = x_bar(idir, :, :)
    adb_tmp(:, :) = adb_ref(idir, :, :)
    b_wrk(:, :) = bdb(idir, :, :)
    call dgbsv_b(n, kl, ku, nrhs, ab, adb_tmp, ldab, ipiv, b, b_wrk, ldb, info)
    bdb(idir, :, :) = b_wrk(:, :)
    adb_ref(idir, :, :) = adb_tmp(:, :)
    if (info /= 0) then
      write (*, *) 'SKIP: DGBSV_B for FD prep info = ', info
      stop 0
    end if

    vjp_ad = 0.0d0
    do j = 1, n
      ilo = max(1, j - ku)
      ihi = min(n, j + kl)
      do i = ilo, ihi
        kd = kl + ku + 1 + i - j
        vjp_ad = vjp_ad + adb_ref(idir, kd, j) * ab_dir(kd, j)
      end do
    end do
    do ir = 1, nrhs
      do i = 1, n
        vjp_ad = vjp_ad + bdb(idir, i, ir) * b_dir(i, ir)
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
        j_plus = j_plus + b_plus(i, ir) * x_bar(idir, i, ir)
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
        j_minus = j_minus + b_minus(i, ir) * x_bar(idir, i, ir)
      end do
    end do

    vjp_fd = (j_plus - j_minus) / (2.0d0 * h)
    abs_error = abs(vjp_fd - vjp_ad)
    abs_reference = max(abs(vjp_ad), abs(vjp_fd), 1.0d-12)
    relative_error = abs_error / abs_reference
    max_err_fd = max(max_err_fd, relative_error)
  end do

  write (*, '(1x,a,es12.4)') 'Max relative error VJP vs FD (per idir): ', max_err_fd
  if (max_err_fd > fail_tol) then
    write (*, *) 'FAIL: VJP vs FD mismatch'
    suite_ok = .false.
  end if

  if (.not. suite_ok) then
    stop 1
  end if

  write (*, '(1x,a)') 'PASS: DGBSV_BV matches DGBSV_B and FD checks.'
end program test_dgbsv_bv
