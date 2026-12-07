! Vector reverse-mode test for CGBSV_BV vs CGBSV_B and FD.
program test_cgbsv_bv
  use lapack_linear_test_helpers, only: lapack_strict_check_cgbsv
  implicit none

  integer, parameter :: n = 8, kl = 2, ku = 1, nrhs = 2, ndir = 3
  integer, parameter :: ldab = 2 * kl + ku + 1
  integer, parameter :: ldb = n
  real, parameter :: h = 1.0e-3
  real, parameter :: fail_tol = 5.0e-2

  integer, parameter :: strict_mat_max_try = 128
  integer :: strict_try
  logical :: strict_ok

  external :: cgbsv, cgbtrf, cgbtrs, cgbsv_b, cgbsv_bv
  interface
    subroutine slarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      real, intent(out) :: x(*)
    end subroutine
  end interface

  integer :: info, info_fd, i, j, idir, ir, ilo, ihi, kd
  integer :: ipiv(n), iseed(4)
  real :: rr(1), ri(1)

  complex :: ab(ldab, n), b(ldb, nrhs)
  complex :: ab_orig(ldab, n), b_orig(ldb, nrhs)
  complex :: adb_bv(ndir, ldab, n), adb_ref(ndir, ldab, n)
  complex :: b_wrk(ldb, nrhs)
  complex :: bdb(ndir, ldb, nrhs)
  complex :: x_bar(ndir, ldb, nrhs)
  complex :: adb_tmp(ldab, n)
  complex :: ab_dir(ldab, n), b_dir(ldb, nrhs)
  complex :: ab_plus(ldab, n), ab_minus(ldab, n)
  complex :: b_plus(ldb, nrhs), b_minus(ldb, nrhs)

  real :: vjp_ad, vjp_fd, j_plus, j_minus
  real :: abs_error, abs_reference, relative_error
  real :: err_a, err_b, max_err_ab, max_err_fd
  logical :: suite_ok

  strict_ok = .false.
  do strict_try = 1, strict_mat_max_try
    iseed = (/3279, MOD(1978+(42 + strict_try - 1)*7, 4096), MOD(1265+(42 + strict_try - 1)*13, 4096), 2*MOD(1544+(42 + strict_try - 1)*19, 2048)+1/)

    ab_orig = (0.0e0, 0.0e0)
    do j = 1, n
      ilo = max(1, j - ku)
      ihi = min(n, j + kl)
      do i = ilo, ihi
        if (i /= j) then
          call slarnv(1, iseed, 1, rr); call slarnv(1, iseed, 1, ri)
          kd = kl + ku + 1 + i - j
          ab_orig(kd, j) = cmplx((rr(1) * 2.0e0 - 1.0e0) * 0.15e0, (ri(1) * 2.0e0 - 1.0e0) * 0.15e0, 4)
        end if
      end do
      kd = kl + ku + 1
      ab_orig(kd, j) = ab_orig(kd, j) + cmplx(4.0e0 * real(n), 0.0e0, 4)
    end do

    do ir = 1, nrhs
      do i = 1, n
        call slarnv(1, iseed, 1, rr); call slarnv(1, iseed, 1, ri)
        b_orig(i, ir) = cmplx(rr(1) * 2.0e0 - 1.0e0, ri(1) * 2.0e0 - 1.0e0, 4)
      end do
    end do

    do idir = 1, ndir
      do ir = 1, nrhs
        do i = 1, n
          call slarnv(1, iseed, 1, rr); call slarnv(1, iseed, 1, ri)
          x_bar(idir, i, ir) = cmplx(rr(1) * 2.0e0 - 1.0e0, ri(1) * 2.0e0 - 1.0e0, 4)
        end do
      end do
    end do

    strict_ok = lapack_strict_check_cgbsv(n, kl, ku, ab_orig, ldab)
    if (strict_ok) exit
  end do
  if (.not. strict_ok) stop 1

  ab = ab_orig
  b = b_orig
  call cgbtrf(n, n, kl, ku, ab, ldab, ipiv, info)
  if (info /= 0) stop 0
  call cgbtrs('N', n, kl, ku, nrhs, ab, ldab, ipiv, b, ldb, info)
  if (info /= 0) stop 0

  suite_ok = .true.

  bdb = x_bar
  call cgbsv_bv(n, kl, ku, nrhs, ab, adb_bv, ldab, ipiv, b, bdb, ldb, info, ndir)
  if (info /= 0) stop 1

  max_err_ab = 0.0e0
  do idir = 1, ndir
    b_wrk(:, :) = x_bar(idir, :, :)
    adb_tmp(:, :) = (0.0e0, 0.0e0)
    call cgbsv_b(n, kl, ku, nrhs, ab, adb_tmp, ldab, ipiv, b, b_wrk, ldb, info)
    adb_ref(idir, :, :) = adb_tmp(:, :)
    if (info /= 0) stop 1
    err_a = 0.0e0
    err_b = 0.0e0
    do j = 1, n
      ilo = max(1, j - ku)
      ihi = min(n, j + kl)
      do i = ilo, ihi
        kd = kl + ku + 1 + i - j
        err_a = max(err_a, abs(adb_bv(idir, kd, j) - adb_ref(idir, kd, j)))
      end do
    end do
    do ir = 1, nrhs
      do i = 1, n
        err_b = max(err_b, abs(bdb(idir, i, ir) - b_wrk(i, ir)))
      end do
    end do
    max_err_ab = max(max_err_ab, err_a, err_b)
  end do
  if (max_err_ab > fail_tol) suite_ok = .false.

  max_err_fd = 0.0e0
  do idir = 1, ndir
    ab_dir = (0.0e0, 0.0e0)
    do j = 1, n
      ilo = max(1, j - ku)
      ihi = min(n, j + kl)
      do i = ilo, ihi
        call slarnv(1, iseed, 1, rr); call slarnv(1, iseed, 1, ri)
        kd = kl + ku + 1 + i - j
        ab_dir(kd, j) = cmplx((rr(1) * 2.0e0 - 1.0e0) * 0.05e0, (ri(1) * 2.0e0 - 1.0e0) * 0.05e0, 4)
      end do
    end do
    do ir = 1, nrhs
      do i = 1, n
        call slarnv(1, iseed, 1, rr); call slarnv(1, iseed, 1, ri)
        b_dir(i, ir) = cmplx(rr(1) * 2.0e0 - 1.0e0, ri(1) * 2.0e0 - 1.0e0, 4)
      end do
    end do

    b_wrk(:, :) = x_bar(idir, :, :)
    adb_tmp(:, :) = adb_ref(idir, :, :)
    call cgbsv_b(n, kl, ku, nrhs, ab, adb_tmp, ldab, ipiv, b, b_wrk, ldb, info)
    adb_ref(idir, :, :) = adb_tmp(:, :)
    bdb(idir, :, :) = b_wrk(:, :)
    if (info /= 0) stop 0

    vjp_ad = 0.0e0
    do j = 1, n
      ilo = max(1, j - ku)
      ihi = min(n, j + kl)
      do i = ilo, ihi
        kd = kl + ku + 1 + i - j
        vjp_ad = vjp_ad + real(real(conjg(adb_ref(idir, kd, j)) * ab_dir(kd, j)))
      end do
    end do
    do ir = 1, nrhs
      do i = 1, n
        vjp_ad = vjp_ad + real(real(conjg(bdb(idir, i, ir)) * b_dir(i, ir)))
      end do
    end do

    ab_plus = ab_orig + h * ab_dir
    b_plus = b_orig + h * b_dir
    call cgbsv(n, kl, ku, nrhs, ab_plus, ldab, ipiv, b_plus, ldb, info_fd)
    if (info_fd /= 0) stop 0
    j_plus = 0.0e0
    do ir = 1, nrhs
      do i = 1, n
        j_plus = j_plus + real(real(conjg(b_plus(i, ir)) * x_bar(idir, i, ir)))
      end do
    end do

    ab_minus = ab_orig - h * ab_dir
    b_minus = b_orig - h * b_dir
    call cgbsv(n, kl, ku, nrhs, ab_minus, ldab, ipiv, b_minus, ldb, info_fd)
    if (info_fd /= 0) stop 0
    j_minus = 0.0e0
    do ir = 1, nrhs
      do i = 1, n
        j_minus = j_minus + real(real(conjg(b_minus(i, ir)) * x_bar(idir, i, ir)))
      end do
    end do

    vjp_fd = (j_plus - j_minus) / (2.0e0 * h)
    abs_error = abs(vjp_fd - vjp_ad)
    abs_reference = max(abs(vjp_ad), abs(vjp_fd), 1.0e-12)
    relative_error = abs_error / abs_reference
    max_err_fd = max(max_err_fd, relative_error)
  end do
  if (max_err_fd > fail_tol) suite_ok = .false.

  write (*, *) 'Max rel error (BV vs B):', max_err_ab
  write (*, *) 'Max rel error (FD):', max_err_fd
  if (.not. suite_ok) then
    write (*, *) 'FAIL: suite not ok'
    stop 1
  end if
  write (*, *) 'PASS'
end program test_cgbsv_bv
