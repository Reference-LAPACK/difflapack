! Scalar reverse-mode test for SPTSV: VJP vs central FD on J = sum_ij X_ij * Xbar_ij.
program test_sptsv_b
  use lapack_linear_test_helpers, only: lapack_strict_check_sptsv
  implicit none

  external :: sptsv, sptsv_b
  interface
    subroutine slarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      real, intent(out) :: x(*)
    end subroutine
  end interface

  integer, parameter :: n = 5, nrhs = 2, ldb = n
  integer, parameter :: nm1 = n - 1
  real, parameter :: h = 1.0e-3

  integer, parameter :: strict_mat_max_try = 128
  integer :: strict_try
  logical :: strict_ok

  integer :: info, info_fd, i, j, k
  integer :: iseed(4)
  real :: rval(1)

  real :: d(n), e(nm1), b(ldb, nrhs)
  real :: d_orig(n), e_orig(nm1), b_orig(ldb, nrhs)
  real :: dd(n), de(nm1), bdb(ldb, nrhs)
  real :: x_bar(ldb, nrhs)

  real :: d_dir(n), e_dir(nm1), b_dir(ldb, nrhs)
  real :: d_plus(n), d_minus(n), e_plus(nm1), e_minus(nm1)
  real :: b_plus(ldb, nrhs), b_minus(ldb, nrhs)

  real :: vjp_ad, vjp_fd, j_plus, j_minus
  real :: abs_error, abs_reference, relative_error
  logical :: has_large_errors

  write (*, '(1x,a)') '========================================'
  write (*, '(1x,a)') 'Testing SPTSV_B (reverse / adjoint solve)'
  write (*, '(1x,a)') '========================================'

  strict_ok = .false.
  do strict_try = 1, strict_mat_max_try
    iseed = (/1837, MOD(1325+(42 + strict_try - 1)*7, 4096), MOD(2772+(42 + strict_try - 1)*13, 4096), 2*MOD(2028+(42 + strict_try - 1)*19, 2048)+1/)

    do i = 1, n
      d_orig(i) = 2.0e0 * real(n)
    end do
    do i = 1, nm1
      call slarnv(1, iseed, 1, rval)
      e_orig(i) = (rval(1) * 2.0e0 - 1.0e0) * 0.2e0
      d_orig(i) = d_orig(i) + abs(e_orig(i))
      d_orig(i + 1) = d_orig(i + 1) + abs(e_orig(i))
    end do

    do j = 1, nrhs
      do i = 1, n
        call slarnv(1, iseed, 1, rval)
        b_orig(i, j) = rval(1) * 2.0e0 - 1.0e0
      end do
    end do

    do i = 1, n
      call slarnv(1, iseed, 1, rval)
      d_dir(i) = (rval(1) * 2.0e0 - 1.0e0) * 0.1e0
    end do
    do i = 1, nm1
      call slarnv(1, iseed, 1, rval)
      e_dir(i) = (rval(1) * 2.0e0 - 1.0e0) * 0.1e0
    end do
    do j = 1, nrhs
      do i = 1, n
        call slarnv(1, iseed, 1, rval)
        b_dir(i, j) = rval(1) * 2.0e0 - 1.0e0
      end do
    end do

    do j = 1, nrhs
      do i = 1, n
        call slarnv(1, iseed, 1, rval)
        x_bar(i, j) = rval(1) * 2.0e0 - 1.0e0
      end do
    end do

    strict_ok = lapack_strict_check_sptsv(n, d_orig, e_orig)
    if (strict_ok) exit
  end do
  if (.not. strict_ok) then
    write (*, *) 'FAIL: strict matrix check (SPTSV) exhausted tries'
    stop 1
  end if

  d = d_orig
  e = e_orig
  b = b_orig
  call sptsv(n, nrhs, d, e, b, ldb, info)
  if (info /= 0) then
    write (*, *) 'SKIP: SPTSV returned info = ', info
    stop 0
  end if

  bdb = x_bar
  call sptsv_b(n, nrhs, d, dd, e, de, b, bdb, ldb, info)
  if (info /= 0) then
    write (*, *) 'SKIP: SPTSV_B returned info = ', info
    stop 0
  end if

  vjp_ad = 0.0e0
  do k = 1, n
    vjp_ad = vjp_ad + dd(k) * d_dir(k)
  end do
  do k = 1, nm1
    vjp_ad = vjp_ad + de(k) * e_dir(k)
  end do
  do j = 1, nrhs
    do i = 1, n
      vjp_ad = vjp_ad + bdb(i, j) * b_dir(i, j)
    end do
  end do

  d_plus = d_orig + h * d_dir
  e_plus = e_orig + h * e_dir
  b_plus = b_orig + h * b_dir
  call sptsv(n, nrhs, d_plus, e_plus, b_plus, ldb, info_fd)
  if (info_fd /= 0) then
    write (*, *) 'SKIP: SPTSV (+h) info = ', info_fd
    stop 0
  end if
  j_plus = 0.0e0
  do j = 1, nrhs
    do i = 1, n
      j_plus = j_plus + b_plus(i, j) * x_bar(i, j)
    end do
  end do

  d_minus = d_orig - h * d_dir
  e_minus = e_orig - h * e_dir
  b_minus = b_orig - h * b_dir
  call sptsv(n, nrhs, d_minus, e_minus, b_minus, ldb, info_fd)
  if (info_fd /= 0) then
    write (*, *) 'SKIP: SPTSV (-h) info = ', info_fd
    stop 0
  end if
  j_minus = 0.0e0
  do j = 1, nrhs
    do i = 1, n
      j_minus = j_minus + b_minus(i, j) * x_bar(i, j)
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
end program test_sptsv_b
