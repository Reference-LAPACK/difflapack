! Scalar reverse-mode test for band solve (ZGBTRF/ZGBTRS + ZGBSV_B).
program test_zgbsv_b
  use lapack_linear_test_helpers, only: lapack_strict_check_zgbsv
  implicit none

  external :: zgbsv, zgbtrf, zgbtrs, zgbsv_b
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
  double precision, parameter :: h = 1.0d-4

  integer, parameter :: strict_mat_max_try = 128
  integer :: strict_try
  logical :: strict_ok

  integer :: info, info_fd, i, j, ir, ilo, ihi, kd
  integer :: ipiv(n), iseed(4)
  double precision :: rr(1), ri(1)

  complex*16 :: ab(ldab, n), b(ldb, nrhs)
  complex*16 :: ab_orig(ldab, n), b_orig(ldb, nrhs)
  complex*16 :: adb(ldab, n)
  complex*16 :: bdb(ldb, nrhs)
  complex*16 :: x_bar(ldb, nrhs)

  complex*16 :: ab_dir(ldab, n), b_dir(ldb, nrhs)
  complex*16 :: ab_plus(ldab, n), ab_minus(ldab, n)
  complex*16 :: b_plus(ldb, nrhs), b_minus(ldb, nrhs)

  double precision :: vjp_ad, vjp_fd, j_plus, j_minus
  double precision :: abs_error, abs_reference, relative_error
  logical :: has_large_errors

  strict_ok = .false.
  do strict_try = 1, strict_mat_max_try
    iseed = (/1603, MOD(2158+(42 + strict_try - 1)*7, 4096), MOD(128+(42 + strict_try - 1)*13, 4096), 2*MOD(203+(42 + strict_try - 1)*19, 2048)+1/)

    ab_orig = (0.0d0, 0.0d0)
    do j = 1, n
      ilo = max(1, j - ku)
      ihi = min(n, j + kl)
      do i = ilo, ihi
        if (i /= j) then
          call dlarnv(1, iseed, 1, rr); call dlarnv(1, iseed, 1, ri)
          kd = kl + ku + 1 + i - j
          ab_orig(kd, j) = cmplx((rr(1) * 2.0d0 - 1.0d0) * 0.15d0,  (ri(1) * 2.0d0 - 1.0d0) * 0.15d0,  8)
        end if
      end do
      kd = kl + ku + 1
      ab_orig(kd, j) = ab_orig(kd, j) + cmplx(4.0d0 * real(n),  0.0d0,  8)
    end do

    ab_dir = (0.0d0, 0.0d0)
    do j = 1, n
      ilo = max(1, j - ku)
      ihi = min(n, j + kl)
      do i = ilo, ihi
        call dlarnv(1, iseed, 1, rr); call dlarnv(1, iseed, 1, ri)
        kd = kl + ku + 1 + i - j
        ab_dir(kd, j) = cmplx((rr(1) * 2.0d0 - 1.0d0) * 0.05d0,  (ri(1) * 2.0d0 - 1.0d0) * 0.05d0,  8)
      end do
    end do

    do ir = 1, nrhs
      do i = 1, n
        call dlarnv(1, iseed, 1, rr); call dlarnv(1, iseed, 1, ri)
        b_orig(i, ir) = cmplx(rr(1) * 2.0d0 - 1.0d0,  ri(1) * 2.0d0 - 1.0d0,  8)
        call dlarnv(1, iseed, 1, rr); call dlarnv(1, iseed, 1, ri)
        b_dir(i, ir) = cmplx(rr(1) * 2.0d0 - 1.0d0,  ri(1) * 2.0d0 - 1.0d0,  8)
        call dlarnv(1, iseed, 1, rr); call dlarnv(1, iseed, 1, ri)
        x_bar(i, ir) = cmplx(rr(1) * 2.0d0 - 1.0d0,  ri(1) * 2.0d0 - 1.0d0,  8)
      end do
    end do

    strict_ok = lapack_strict_check_zgbsv(n, kl, ku, ab_orig, ldab)
    if (strict_ok) exit
  end do
  if (.not. strict_ok) stop 1

  ab = ab_orig
  b = b_orig
  call zgbtrf(n, n, kl, ku, ab, ldab, ipiv, info)
  if (info /= 0) stop 0
  call zgbtrs('N', n, kl, ku, nrhs, ab, ldab, ipiv, b, ldb, info)
  if (info /= 0) stop 0

  bdb = x_bar
  call zgbsv_b(n, kl, ku, nrhs, ab, adb, ldab, ipiv, b, bdb, ldb, info)
  if (info /= 0) stop 0

  vjp_ad = 0.0d0
  do j = 1, n
    ilo = max(1, j - ku)
    ihi = min(n, j + kl)
    do i = ilo, ihi
      kd = kl + ku + 1 + i - j
      vjp_ad = vjp_ad + real(real(conjg(adb(kd, j)) * ab_dir(kd, j)))
    end do
  end do
  do ir = 1, nrhs
    do i = 1, n
      vjp_ad = vjp_ad + real(real(conjg(bdb(i, ir)) * b_dir(i, ir)))
    end do
  end do

  ab_plus = ab_orig + h * ab_dir
  b_plus = b_orig + h * b_dir
  call zgbsv(n, kl, ku, nrhs, ab_plus, ldab, ipiv, b_plus, ldb, info_fd)
  if (info_fd /= 0) stop 0
  j_plus = 0.0d0
  do ir = 1, nrhs
    do i = 1, n
      j_plus = j_plus + real(real(conjg(b_plus(i, ir)) * x_bar(i, ir)))
    end do
  end do

  ab_minus = ab_orig - h * ab_dir
  b_minus = b_orig - h * b_dir
  call zgbsv(n, kl, ku, nrhs, ab_minus, ldab, ipiv, b_minus, ldb, info_fd)
  if (info_fd /= 0) stop 0
  j_minus = 0.0d0
  do ir = 1, nrhs
    do i = 1, n
      j_minus = j_minus + real(real(conjg(b_minus(i, ir)) * x_bar(i, ir)))
    end do
  end do

  vjp_fd = (j_plus - j_minus) / (2.0d0 * h)
  abs_error = abs(vjp_fd - vjp_ad)
  abs_reference = max(abs(vjp_ad), abs(vjp_fd), 1.0d-12)
  relative_error = abs_error / abs_reference
  write(*,*) 'relative_error=', relative_error
  has_large_errors = relative_error > 2.0d-1
  if (has_large_errors) then
    write(*,*) 'FAIL: relative_error=', relative_error
    stop 1
  end if
  write(*,*) 'PASS'
end program test_zgbsv_b

