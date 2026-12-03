! Reverse test for SPTSVX_B.
program test_sptsvx_b
  use lapack_linear_test_helpers, only: lapack_strict_check_sptsvx
  implicit none

  integer, parameter :: n = 5, nrhs = 2, ldb = n, ldx = n
  integer, parameter :: nm1 = max(1, n - 1)
  real, parameter :: h = 1.0e-3
  character(len=1), parameter :: fact = 'N'

  integer, parameter :: strict_mat_max_try = 128
  integer :: strict_try, info, info_fd, i, j, k
  integer :: iseed(4)
  logical :: strict_ok
  real :: rval(1), vjp_ad, vjp_fd, j_p, j_m, rel_err
  real :: d(n), e(nm1), df(n), ef(nm1), b(ldb, nrhs), x(ldx, nrhs)
  real :: dd(n), ed(nm1), bdb(ldb, nrhs), x_bar(ldb, nrhs)
  real :: d_o(n), e_o(nm1), b_o(ldb, nrhs)
  real :: d_d(n), e_d(nm1), b_d(ldb, nrhs)
  real :: d_p(n), d_m(n), e_p(nm1), e_m(nm1), b_p(ldb, nrhs), b_m(ldb, nrhs)
  real :: work(2 * n), ferr(nrhs), berr(nrhs), rcond
  real :: df_w(n), ef_w(nm1), x_fd(ldx, nrhs)

  external :: sptsvx, sptsvx_b
  interface
    subroutine slarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      real, intent(out) :: x(*)
    end subroutine
  end interface

  strict_ok = .false.
  do strict_try = 1, strict_mat_max_try
    iseed = (/1061, MOD(2139+(42 + strict_try - 1)*7, 4096), MOD(1959+(42 + strict_try - 1)*13, 4096), 2*MOD(1052+(42 + strict_try - 1)*19, 2048)+1/)
    do i = 1, n
      d_o(i) = 2.0e0 * real(n)
    end do
    do i = 1, nm1
      call slarnv(1, iseed, 1, rval)
      e_o(i) = (rval(1) * 2.0e0 - 1.0e0) * 0.2e0
      d_o(i) = d_o(i) + abs(e_o(i))
      d_o(i + 1) = d_o(i + 1) + abs(e_o(i))
    end do
    do j = 1, nrhs
      do i = 1, n
        call slarnv(1, iseed, 1, rval)
        b_o(i, j) = rval(1) * 2.0e0 - 1.0e0
      end do
    end do
    do i = 1, n
      call slarnv(1, iseed, 1, rval)
      d_d(i) = (rval(1) * 2.0e0 - 1.0e0) * 0.08e0
    end do
    do i = 1, nm1
      call slarnv(1, iseed, 1, rval)
      e_d(i) = (rval(1) * 2.0e0 - 1.0e0) * 0.08e0
    end do
    do j = 1, nrhs
      do i = 1, n
        call slarnv(1, iseed, 1, rval)
        b_d(i, j) = rval(1) * 2.0e0 - 1.0e0
      end do
    end do
    do j = 1, nrhs
      do i = 1, n
        call slarnv(1, iseed, 1, rval)
        x_bar(i, j) = rval(1) * 2.0e0 - 1.0e0
      end do
    end do
    strict_ok = lapack_strict_check_sptsvx(n, d_o, e_o)
    if (strict_ok) exit
  end do
  if (.not. strict_ok) stop 1

  d = d_o
  e = e_o
  b = b_o
  call sptsvx(fact, n, nrhs, d, e, df, ef, b, ldb, x, ldx, rcond, ferr, berr, work, info)
  if (info /= 0) stop 0

  bdb = x_bar
  call sptsvx_b(n, nrhs, df, ef, dd, ed, x, bdb, ldx, ldb, info)
  if (info /= 0) stop 0

  vjp_ad = 0.0e0
  do k = 1, n
    vjp_ad = vjp_ad + dd(k) * d_d(k)
  end do
  do k = 1, nm1
    vjp_ad = vjp_ad + ed(k) * e_d(k)
  end do
  do j = 1, nrhs
    do i = 1, n
      vjp_ad = vjp_ad + bdb(i, j) * b_d(i, j)
    end do
  end do

  d_p = d_o + h * d_d
  e_p = e_o + h * e_d
  b_p = b_o + h * b_d
  call sptsvx(fact, n, nrhs, d_p, e_p, df_w, ef_w, b_p, ldb, x_fd, ldx, rcond, ferr, berr, work, info_fd)
  if (info_fd /= 0) stop 0
  j_p = 0.0e0
  do j = 1, nrhs
    do i = 1, n
      j_p = j_p + x_fd(i, j) * x_bar(i, j)
    end do
  end do
  d_m = d_o - h * d_d
  e_m = e_o - h * e_d
  b_m = b_o - h * b_d
  call sptsvx(fact, n, nrhs, d_m, e_m, df_w, ef_w, b_m, ldb, x_fd, ldx, rcond, ferr, berr, work, info_fd)
  if (info_fd /= 0) stop 0
  j_m = 0.0e0
  do j = 1, nrhs
    do i = 1, n
      j_m = j_m + x_fd(i, j) * x_bar(i, j)
    end do
  end do

  vjp_fd = (j_p - j_m) / (2.0e0 * h)
  rel_err = abs(vjp_fd - vjp_ad) / max(abs(vjp_ad), abs(vjp_fd), 1.0e-12)
  write (*, '(1x,a,es12.4)') 'Rel err VJP: ', rel_err
  if (rel_err > 5.0e-2) stop 1
  write (*, '(1x,a)') 'PASS.'
end program test_sptsvx_b
