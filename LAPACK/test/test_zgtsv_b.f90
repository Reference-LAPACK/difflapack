! Scalar reverse-mode test for ZGTSV-style tridiagonal solve (ZGTTRF/ZGTTRS + ZGTSV_B).
program test_zgtsv_b
  use lapack_linear_test_helpers, only: lapack_strict_check_zgtsv
  implicit none

  external :: zgtsv, zgttrf, zgttrs, zgtsv_b
  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
    end subroutine
  end interface

  integer, parameter :: n = 5, nrhs = 2, ldb = n
  integer, parameter :: nm1 = n - 1
  integer, parameter :: nm2 = max(1, n - 2)
  double precision, parameter :: h = 1.0d-6

  integer, parameter :: strict_mat_max_try = 128
  integer :: strict_try
  logical :: strict_ok

  integer :: info, info_fd, i, j, k
  integer :: ipiv(n), iseed(4)
  double precision :: rr(1), ri(1)

  complex*16 :: dl(nm1), d(n), du(nm1), du2(nm2), b(ldb, nrhs)
  complex*16 :: dl_orig(nm1), d_orig(n), du_orig(nm1), b_orig(ldb, nrhs)
  complex*16 :: ddl(nm1), dd_bar(n), ddu(nm1)
  complex*16 :: bdb(ldb, nrhs)
  complex*16 :: x_bar(ldb, nrhs)

  complex*16 :: dl_dir(nm1), d_dir(n), du_dir(nm1), b_dir(ldb, nrhs)
  complex*16 :: dl_plus(nm1), dl_minus(nm1), d_plus(n), d_minus(n)
  complex*16 :: du_plus(nm1), du_minus(nm1)
  complex*16 :: b_plus(ldb, nrhs), b_minus(ldb, nrhs)

  double precision :: vjp_ad, vjp_fd, j_plus, j_minus
  double precision :: abs_error, abs_reference, relative_error
  logical :: has_large_errors

  strict_ok = .false.
  do strict_try = 1, strict_mat_max_try
    iseed = (/1113, MOD(2397+(42 + strict_try - 1)*7, 4096), MOD(3610+(42 + strict_try - 1)*13, 4096), 2*MOD(315+(42 + strict_try - 1)*19, 2048)+1/)

    do i = 1, n
      d_orig(i) = cmplx(3.0d0 * dble(n), 0.0d0, 8)
    end do
    do i = 1, nm1
      call dlarnv(1, iseed, 1, rr); call dlarnv(1, iseed, 1, ri)
      dl_orig(i) = cmplx((rr(1) * 2.0d0 - 1.0d0) * 0.25d0, (ri(1) * 2.0d0 - 1.0d0) * 0.25d0, 8)
      call dlarnv(1, iseed, 1, rr); call dlarnv(1, iseed, 1, ri)
      du_orig(i) = cmplx((rr(1) * 2.0d0 - 1.0d0) * 0.25d0, (ri(1) * 2.0d0 - 1.0d0) * 0.25d0, 8)
      d_orig(i) = d_orig(i) + cmplx(abs(dl_orig(i)) + abs(du_orig(i)), 0.0d0, 8)
      d_orig(i + 1) = d_orig(i + 1) + cmplx(abs(dl_orig(i)) + abs(du_orig(i)), 0.0d0, 8)
    end do

    do j = 1, nrhs
      do i = 1, n
        call dlarnv(1, iseed, 1, rr); call dlarnv(1, iseed, 1, ri)
        b_orig(i, j) = cmplx(rr(1) * 2.0d0 - 1.0d0, ri(1) * 2.0d0 - 1.0d0, 8)
        call dlarnv(1, iseed, 1, rr); call dlarnv(1, iseed, 1, ri)
        b_dir(i, j) = cmplx(rr(1) * 2.0d0 - 1.0d0, ri(1) * 2.0d0 - 1.0d0, 8)
        call dlarnv(1, iseed, 1, rr); call dlarnv(1, iseed, 1, ri)
        x_bar(i, j) = cmplx(rr(1) * 2.0d0 - 1.0d0, ri(1) * 2.0d0 - 1.0d0, 8)
      end do
    end do

    do i = 1, nm1
      call dlarnv(1, iseed, 1, rr); call dlarnv(1, iseed, 1, ri)
      dl_dir(i) = cmplx((rr(1) * 2.0d0 - 1.0d0) * 0.08d0, (ri(1) * 2.0d0 - 1.0d0) * 0.08d0, 8)
      call dlarnv(1, iseed, 1, rr); call dlarnv(1, iseed, 1, ri)
      du_dir(i) = cmplx((rr(1) * 2.0d0 - 1.0d0) * 0.08d0, (ri(1) * 2.0d0 - 1.0d0) * 0.08d0, 8)
    end do
    do i = 1, n
      call dlarnv(1, iseed, 1, rr); call dlarnv(1, iseed, 1, ri)
      d_dir(i) = cmplx((rr(1) * 2.0d0 - 1.0d0) * 0.08d0, (ri(1) * 2.0d0 - 1.0d0) * 0.08d0, 8)
    end do

    strict_ok = lapack_strict_check_zgtsv(n, dl_orig, d_orig, du_orig)
    if (strict_ok) exit
  end do
  if (.not. strict_ok) stop 1

  dl = dl_orig
  d = d_orig
  du = du_orig
  b = b_orig
  call zgttrf(n, dl, d, du, du2, ipiv, info)
  if (info /= 0) stop 0
  call zgttrs('N', n, nrhs, dl, d, du, du2, ipiv, b, ldb, info)
  if (info /= 0) stop 0

  bdb = x_bar
  call zgtsv_b(n, nrhs, dl, ddl, d, dd_bar, du, ddu, du2, ipiv, b, bdb, ldb, info)
  if (info /= 0) stop 0

  vjp_ad = 0.0d0
  do k = 1, nm1
    vjp_ad = vjp_ad + dble(real(dconjg(ddl(k)) * dl_dir(k) + dconjg(ddu(k)) * du_dir(k)))
  end do
  do k = 1, n
    vjp_ad = vjp_ad + dble(real(dconjg(dd_bar(k)) * d_dir(k)))
  end do
  do j = 1, nrhs
    do i = 1, n
      vjp_ad = vjp_ad + dble(real(dconjg(bdb(i, j)) * b_dir(i, j)))
    end do
  end do

  dl_plus = dl_orig + h * dl_dir
  d_plus = d_orig + h * d_dir
  du_plus = du_orig + h * du_dir
  b_plus = b_orig + h * b_dir
  call zgtsv(n, nrhs, dl_plus, d_plus, du_plus, b_plus, ldb, info_fd)
  if (info_fd /= 0) stop 0
  j_plus = 0.0d0
  do j = 1, nrhs
    do i = 1, n
      j_plus = j_plus + dble(real(dconjg(b_plus(i, j)) * x_bar(i, j)))
    end do
  end do

  dl_minus = dl_orig - h * dl_dir
  d_minus = d_orig - h * d_dir
  du_minus = du_orig - h * du_dir
  b_minus = b_orig - h * b_dir
  call zgtsv(n, nrhs, dl_minus, d_minus, du_minus, b_minus, ldb, info_fd)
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
end program test_zgtsv_b

