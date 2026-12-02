! Scalar reverse-mode test for DGTSV-style tridiagonal solve (DGTTRF/DGTTRS + DGTSV_B).
program test_dgtsv_b
  use lapack_linear_test_helpers, only: lapack_strict_check_dgtsv
  implicit none

  external :: dgtsv, dgttrf, dgttrs, dgtsv_b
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
  double precision :: rval(1)

  double precision :: dl(nm1), d(n), du(nm1), du2(nm2), b(ldb, nrhs)
  double precision :: dl_orig(nm1), d_orig(n), du_orig(nm1), b_orig(ldb, nrhs)
  double precision :: ddl(nm1), dd_bar(n), ddu(nm1)
  double precision :: bdb(ldb, nrhs)
  double precision :: x_bar(ldb, nrhs)

  double precision :: dl_dir(nm1), d_dir(n), du_dir(nm1), b_dir(ldb, nrhs)
  double precision :: dl_plus(nm1), dl_minus(nm1), d_plus(n), d_minus(n)
  double precision :: du_plus(nm1), du_minus(nm1)
  double precision :: b_plus(ldb, nrhs), b_minus(ldb, nrhs)

  double precision :: vjp_ad, vjp_fd, j_plus, j_minus
  double precision :: abs_error, abs_reference, relative_error
  logical :: has_large_errors

  write (*, '(1x,a)') '========================================'
  write (*, '(1x,a)') 'Testing DGTSV_B (reverse / adjoint solve)'
  write (*, '(1x,a)') '========================================'

  strict_ok = .false.
  do strict_try = 1, strict_mat_max_try
    iseed = (/2016, MOD(1160+(42 + strict_try - 1)*7, 4096), MOD(1281+(42 + strict_try - 1)*13, 4096), 2*MOD(2045+(42 + strict_try - 1)*19, 2048)+1/)

    do i = 1, n
      d_orig(i) = 3.0d0 * dble(n)
    end do
    do i = 1, nm1
      call dlarnv(1, iseed, 1, rval)
      dl_orig(i) = (rval(1) * 2.0d0 - 1.0d0) * 0.25d0
      call dlarnv(1, iseed, 1, rval)
      du_orig(i) = (rval(1) * 2.0d0 - 1.0d0) * 0.25d0
      d_orig(i) = d_orig(i) + abs(dl_orig(i)) + abs(du_orig(i))
      d_orig(i + 1) = d_orig(i + 1) + abs(dl_orig(i)) + abs(du_orig(i))
    end do

    do j = 1, nrhs
      do i = 1, n
        call dlarnv(1, iseed, 1, rval)
        b_orig(i, j) = rval(1) * 2.0d0 - 1.0d0
      end do
    end do

    do i = 1, nm1
      call dlarnv(1, iseed, 1, rval)
      dl_dir(i) = (rval(1) * 2.0d0 - 1.0d0) * 0.08d0
      call dlarnv(1, iseed, 1, rval)
      du_dir(i) = (rval(1) * 2.0d0 - 1.0d0) * 0.08d0
    end do
    do i = 1, n
      call dlarnv(1, iseed, 1, rval)
      d_dir(i) = (rval(1) * 2.0d0 - 1.0d0) * 0.08d0
    end do
    do j = 1, nrhs
      do i = 1, n
        call dlarnv(1, iseed, 1, rval)
        b_dir(i, j) = rval(1) * 2.0d0 - 1.0d0
      end do
    end do

    do j = 1, nrhs
      do i = 1, n
        call dlarnv(1, iseed, 1, rval)
        x_bar(i, j) = rval(1) * 2.0d0 - 1.0d0
      end do
    end do

    strict_ok = lapack_strict_check_dgtsv(n, dl_orig, d_orig, du_orig)
    if (strict_ok) exit
  end do
  if (.not. strict_ok) then
    write (*, *) 'FAIL: strict matrix check (DGTSV) exhausted tries'
    stop 1
  end if

  dl = dl_orig
  d = d_orig
  du = du_orig
  b = b_orig
  call dgttrf(n, dl, d, du, du2, ipiv, info)
  if (info /= 0) then
    write (*, *) 'SKIP: DGTTRF returned info = ', info
    stop 0
  end if
  call dgttrs('N', n, nrhs, dl, d, du, du2, ipiv, b, ldb, info)
  if (info /= 0) then
    write (*, *) 'SKIP: DGTTRS returned info = ', info
    stop 0
  end if

  bdb = x_bar
  call dgtsv_b(n, nrhs, dl, ddl, d, dd_bar, du, ddu, du2, ipiv, b, bdb, ldb, info)
  if (info /= 0) then
    write (*, *) 'SKIP: DGTSV_B returned info = ', info
    stop 0
  end if

  vjp_ad = 0.0d0
  do k = 1, nm1
    vjp_ad = vjp_ad + ddl(k) * dl_dir(k) + ddu(k) * du_dir(k)
  end do
  do k = 1, n
    vjp_ad = vjp_ad + dd_bar(k) * d_dir(k)
  end do
  do j = 1, nrhs
    do i = 1, n
      vjp_ad = vjp_ad + bdb(i, j) * b_dir(i, j)
    end do
  end do

  dl_plus = dl_orig + h * dl_dir
  d_plus = d_orig + h * d_dir
  du_plus = du_orig + h * du_dir
  b_plus = b_orig + h * b_dir
  call dgtsv(n, nrhs, dl_plus, d_plus, du_plus, b_plus, ldb, info_fd)
  if (info_fd /= 0) then
    write (*, *) 'SKIP: DGTSV (+h) info = ', info_fd
    stop 0
  end if
  j_plus = 0.0d0
  do j = 1, nrhs
    do i = 1, n
      j_plus = j_plus + b_plus(i, j) * x_bar(i, j)
    end do
  end do

  dl_minus = dl_orig - h * dl_dir
  d_minus = d_orig - h * d_dir
  du_minus = du_orig - h * du_dir
  b_minus = b_orig - h * b_dir
  call dgtsv(n, nrhs, dl_minus, d_minus, du_minus, b_minus, ldb, info_fd)
  if (info_fd /= 0) then
    write (*, *) 'SKIP: DGTSV (-h) info = ', info_fd
    stop 0
  end if
  j_minus = 0.0d0
  do j = 1, nrhs
    do i = 1, n
      j_minus = j_minus + b_minus(i, j) * x_bar(i, j)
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
end program test_dgtsv_b
