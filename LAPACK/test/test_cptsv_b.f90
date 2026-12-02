! Scalar reverse-mode test for CPTSV_B (D real, E complex).
program test_cptsv_b
  use lapack_linear_test_helpers, only: lapack_strict_check_cptsv
  implicit none

  external :: cptsv, cptsv_b
  interface
    subroutine slarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      real, intent(out) :: x(*)
    end subroutine
  end interface

  integer, parameter :: n = 5, nrhs = 2, ldb = n
  integer, parameter :: nm1 = n - 1
  real, parameter :: h = 1.0e-4

  integer, parameter :: strict_mat_max_try = 128
  integer :: strict_try
  logical :: strict_ok

  integer :: info, info_fd, i, j, k
  integer :: iseed(4)
  real :: rr(1), ri(1)

  real :: d(n), dd(n)
  complex :: e(nm1), ed(nm1)
  real :: d_orig(n)
  complex :: e_orig(nm1), b(ldb, nrhs)
  complex :: b_orig(ldb, nrhs), bdb(ldb, nrhs)
  complex :: x_bar(ldb, nrhs)
  real :: d_dir(n)
  complex :: e_dir(nm1), b_dir(ldb, nrhs)
  real :: d_plus(n), d_minus(n)
  complex :: e_plus(nm1), e_minus(nm1)
  complex :: b_plus(ldb, nrhs), b_minus(ldb, nrhs)

  real :: vjp_ad, vjp_fd, j_plus, j_minus
  real :: abs_error, abs_reference, relative_error
  logical :: has_large_errors

  strict_ok = .false.
  do strict_try = 1, strict_mat_max_try
    iseed = (/1493, MOD(2795+(42 + strict_try - 1)*7, 4096), MOD(2560+(42 + strict_try - 1)*13, 4096), 2*MOD(302+(42 + strict_try - 1)*19, 2048)+1/)

    do i = 1, n
      d_orig(i) = 2.0e0 * real(n)
    end do
    do i = 1, nm1
      call slarnv(1, iseed, 1, rr); call slarnv(1, iseed, 1, ri)
      e_orig(i) = cmplx((rr(1) * 2.0e0 - 1.0e0) * 0.2e0, (ri(1) * 2.0e0 - 1.0e0) * 0.2e0, 4)
      d_orig(i) = d_orig(i) + abs(e_orig(i))
      d_orig(i + 1) = d_orig(i + 1) + abs(e_orig(i))
    end do

    do j = 1, nrhs
      do i = 1, n
        call slarnv(1, iseed, 1, rr); call slarnv(1, iseed, 1, ri)
        b_orig(i, j) = cmplx(rr(1) * 2.0e0 - 1.0e0, ri(1) * 2.0e0 - 1.0e0, 4)
      end do
    end do

    do i = 1, n
      call slarnv(1, iseed, 1, rr)
      d_dir(i) = (rr(1) * 2.0e0 - 1.0e0) * 0.1e0
    end do
    do i = 1, nm1
      call slarnv(1, iseed, 1, rr); call slarnv(1, iseed, 1, ri)
      e_dir(i) = cmplx((rr(1) * 2.0e0 - 1.0e0) * 0.1e0, (ri(1) * 2.0e0 - 1.0e0) * 0.1e0, 4)
    end do
    do j = 1, nrhs
      do i = 1, n
        call slarnv(1, iseed, 1, rr); call slarnv(1, iseed, 1, ri)
        b_dir(i, j) = cmplx(rr(1) * 2.0e0 - 1.0e0, ri(1) * 2.0e0 - 1.0e0, 4)
        call slarnv(1, iseed, 1, rr); call slarnv(1, iseed, 1, ri)
        x_bar(i, j) = cmplx(rr(1) * 2.0e0 - 1.0e0, ri(1) * 2.0e0 - 1.0e0, 4)
      end do
    end do

    strict_ok = lapack_strict_check_cptsv(n, d_orig, e_orig)
    if (strict_ok) exit
  end do
  if (.not. strict_ok) stop 1

  d = d_orig
  e = e_orig
  b = b_orig
  call cptsv(n, nrhs, d, e, b, ldb, info)
  if (info /= 0) stop 0

  bdb = x_bar
  call cptsv_b(n, nrhs, d, dd, e, ed, b, bdb, ldb, info)
  if (info /= 0) stop 0

  vjp_ad = 0.0e0
  do k = 1, n
    vjp_ad = vjp_ad + dd(k) * d_dir(k)
  end do
  do k = 1, nm1
    vjp_ad = vjp_ad + real(real(conjg(ed(k)) * e_dir(k)))
  end do
  do j = 1, nrhs
    do i = 1, n
      vjp_ad = vjp_ad + real(real(conjg(bdb(i, j)) * b_dir(i, j)))
    end do
  end do

  d_plus = d_orig + h * d_dir
  e_plus = e_orig + h * e_dir
  b_plus = b_orig + h * b_dir
  call cptsv(n, nrhs, d_plus, e_plus, b_plus, ldb, info_fd)
  if (info_fd /= 0) stop 0
  j_plus = 0.0e0
  do j = 1, nrhs
    do i = 1, n
      j_plus = j_plus + real(real(conjg(b_plus(i, j)) * x_bar(i, j)))
    end do
  end do

  d_minus = d_orig - h * d_dir
  e_minus = e_orig - h * e_dir
  b_minus = b_orig - h * b_dir
  call cptsv(n, nrhs, d_minus, e_minus, b_minus, ldb, info_fd)
  if (info_fd /= 0) stop 0
  j_minus = 0.0e0
  do j = 1, nrhs
    do i = 1, n
      j_minus = j_minus + real(real(conjg(b_minus(i, j)) * x_bar(i, j)))
    end do
  end do

  vjp_fd = (j_plus - j_minus) / (2.0e0 * h)
  abs_error = abs(vjp_fd - vjp_ad)
  abs_reference = max(abs(vjp_ad), abs(vjp_fd), 1.0e-12)
  relative_error = abs_error / abs_reference
  has_large_errors = relative_error > 2.0e-1

  write (*, '(1x,a,es12.4)') 'Max rel err (VJP vs FD): ', relative_error

  if (has_large_errors) stop 1
end program test_cptsv_b
