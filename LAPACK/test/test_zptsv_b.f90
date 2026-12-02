! Scalar reverse-mode test for ZPTSV_B (D real, E complex).
program test_zptsv_b
  use lapack_linear_test_helpers, only: lapack_strict_check_zptsv
  implicit none

  external :: zptsv, zptsv_b
  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
    end subroutine
  end interface

  integer, parameter :: n = 5, nrhs = 2, ldb = n
  integer, parameter :: nm1 = n - 1
  double precision, parameter :: h = 1.0d-6

  integer, parameter :: strict_mat_max_try = 128
  integer :: strict_try
  logical :: strict_ok

  integer :: info, info_fd, i, j, k
  integer :: iseed(4)
  double precision :: rr(1), ri(1)

  double precision :: d(n), dd(n)
  complex*16 :: e(nm1), ed(nm1)
  double precision :: d_orig(n)
  complex*16 :: e_orig(nm1), b(ldb, nrhs)
  complex*16 :: b_orig(ldb, nrhs), bdb(ldb, nrhs)
  complex*16 :: x_bar(ldb, nrhs)
  double precision :: d_dir(n)
  complex*16 :: e_dir(nm1), b_dir(ldb, nrhs)
  double precision :: d_plus(n), d_minus(n)
  complex*16 :: e_plus(nm1), e_minus(nm1)
  complex*16 :: b_plus(ldb, nrhs), b_minus(ldb, nrhs)

  double precision :: vjp_ad, vjp_fd, j_plus, j_minus
  double precision :: abs_error, abs_reference, relative_error
  logical :: has_large_errors

  strict_ok = .false.
  do strict_try = 1, strict_mat_max_try
    iseed = (/2197, MOD(2430+(42 + strict_try - 1)*7, 4096), MOD(3385+(42 + strict_try - 1)*13, 4096), 2*MOD(1262+(42 + strict_try - 1)*19, 2048)+1/)

    do i = 1, n
      d_orig(i) = 2.0d0 * dble(n)
    end do
    do i = 1, nm1
      call dlarnv(1, iseed, 1, rr); call dlarnv(1, iseed, 1, ri)
      e_orig(i) = cmplx((rr(1) * 2.0d0 - 1.0d0) * 0.2d0, (ri(1) * 2.0d0 - 1.0d0) * 0.2d0, 8)
      d_orig(i) = d_orig(i) + abs(e_orig(i))
      d_orig(i + 1) = d_orig(i + 1) + abs(e_orig(i))
    end do

    do j = 1, nrhs
      do i = 1, n
        call dlarnv(1, iseed, 1, rr); call dlarnv(1, iseed, 1, ri)
        b_orig(i, j) = cmplx(rr(1) * 2.0d0 - 1.0d0, ri(1) * 2.0d0 - 1.0d0, 8)
      end do
    end do

    do i = 1, n
      call dlarnv(1, iseed, 1, rr)
      d_dir(i) = (rr(1) * 2.0d0 - 1.0d0) * 0.1d0
    end do
    do i = 1, nm1
      call dlarnv(1, iseed, 1, rr); call dlarnv(1, iseed, 1, ri)
      e_dir(i) = cmplx((rr(1) * 2.0d0 - 1.0d0) * 0.1d0, (ri(1) * 2.0d0 - 1.0d0) * 0.1d0, 8)
    end do
    do j = 1, nrhs
      do i = 1, n
        call dlarnv(1, iseed, 1, rr); call dlarnv(1, iseed, 1, ri)
        b_dir(i, j) = cmplx(rr(1) * 2.0d0 - 1.0d0, ri(1) * 2.0d0 - 1.0d0, 8)
        call dlarnv(1, iseed, 1, rr); call dlarnv(1, iseed, 1, ri)
        x_bar(i, j) = cmplx(rr(1) * 2.0d0 - 1.0d0, ri(1) * 2.0d0 - 1.0d0, 8)
      end do
    end do

    strict_ok = lapack_strict_check_zptsv(n, d_orig, e_orig)
    if (strict_ok) exit
  end do
  if (.not. strict_ok) stop 1

  d = d_orig
  e = e_orig
  b = b_orig
  call zptsv(n, nrhs, d, e, b, ldb, info)
  if (info /= 0) stop 0

  bdb = x_bar
  call zptsv_b(n, nrhs, d, dd, e, ed, b, bdb, ldb, info)
  if (info /= 0) stop 0

  vjp_ad = 0.0d0
  do k = 1, n
    vjp_ad = vjp_ad + dd(k) * d_dir(k)
  end do
  do k = 1, nm1
    vjp_ad = vjp_ad + dble(real(dconjg(ed(k)) * e_dir(k)))
  end do
  do j = 1, nrhs
    do i = 1, n
      vjp_ad = vjp_ad + dble(real(dconjg(bdb(i, j)) * b_dir(i, j)))
    end do
  end do

  d_plus = d_orig + h * d_dir
  e_plus = e_orig + h * e_dir
  b_plus = b_orig + h * b_dir
  call zptsv(n, nrhs, d_plus, e_plus, b_plus, ldb, info_fd)
  if (info_fd /= 0) stop 0
  j_plus = 0.0d0
  do j = 1, nrhs
    do i = 1, n
      j_plus = j_plus + dble(real(dconjg(b_plus(i, j)) * x_bar(i, j)))
    end do
  end do

  d_minus = d_orig - h * d_dir
  e_minus = e_orig - h * e_dir
  b_minus = b_orig - h * b_dir
  call zptsv(n, nrhs, d_minus, e_minus, b_minus, ldb, info_fd)
  if (info_fd /= 0) stop 0
  j_minus = 0.0d0
  do j = 1, nrhs
    do i = 1, n
      j_minus = j_minus + dble(real(dconjg(b_minus(i, j)) * x_bar(i, j)))
    end do
  end do

  vjp_fd = (j_plus - j_minus) / (2.0d0 * h)
  abs_error = abs(vjp_fd - vjp_ad)
  abs_reference = max(abs(vjp_ad), abs(vjp_fd), 1.0d-12)
  relative_error = abs_error / abs_reference
  has_large_errors = relative_error > 1.0d-3

  write (*, '(1x,a,es12.4)') 'Max rel err (VJP vs FD): ', relative_error

  if (has_large_errors) stop 1
end program test_zptsv_b
