! Vector reverse for ZPTSVX_BV.
program test_zptsvx_bv
  use lapack_linear_test_helpers, only: lapack_strict_check_zptsvx
  implicit none

  integer, parameter :: n = 5, nrhs = 2, ldb = n, ldx = n, ndir = 3
  integer, parameter :: nm1 = max(1, n - 1)
  double precision, parameter :: h = 1.0d-6, fail_tol = 1.0d-3
  character(len=1), parameter :: fact = 'N'

  integer, parameter :: strict_mat_max_try = 128
  integer :: strict_try, info, info_fd, i, j, k, idir
  integer :: iseed(4)
  logical :: strict_ok, suite_ok
  double precision :: rr(1), ri(1), err_d, err_e, err_b, max_ab, max_fd
  double precision :: vjp_ad, vjp_fd, j_p, j_m

  double precision :: d(n), df(n), d_o(n), d_d(n), d_p(n), d_m(n)
  complex*16 :: e(nm1), ef(nm1), e_o(nm1)
  double precision :: dd_bv(ndir, n), dd_r(n)
  complex*16 :: de_bv(ndir, nm1), ed_r(nm1), e_d(nm1), e_p(nm1), e_m(nm1)
  complex*16 :: b(ldb, nrhs), x(ldx, nrhs), bdb(ndir, ldb, nrhs), b_wrk(ldb, nrhs)
  complex*16 :: b_o(ldb, nrhs), b_d(ldb, nrhs), b_p(ldb, nrhs), b_m(ldb, nrhs)
  complex*16 :: x_bar(ndir, ldb, nrhs)
  complex*16 :: work(2 * n)
  double precision :: rwork(n), ferr(nrhs), berr(nrhs), rcond
  double precision :: df_w(n)
  complex*16 :: ef_w(nm1), x_fd(ldx, nrhs)

  external :: zptsvx, zptsvx_b, zptsvx_bv
  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
    end subroutine
  end interface

  suite_ok = .true.
  strict_ok = .false.
  do strict_try = 1, strict_mat_max_try
    iseed = (/2535, MOD(76+(42 + strict_try - 1)*7, 4096), MOD(3063+(42 + strict_try - 1)*13, 4096), 2*MOD(214+(42 + strict_try - 1)*19, 2048)+1/)
    do i = 1, n
      d_o(i) = 2.0d0 * dble(n)
    end do
    do i = 1, nm1
      call dlarnv(1, iseed, 1, rr); call dlarnv(1, iseed, 1, ri)
      e_o(i) = cmplx((rr(1) * 2.0d0 - 1.0d0) * 0.2d0, (ri(1) * 2.0d0 - 1.0d0) * 0.2d0, 8)
      d_o(i) = d_o(i) + abs(e_o(i))
      d_o(i + 1) = d_o(i + 1) + abs(e_o(i))
    end do
    do j = 1, nrhs
      do i = 1, n
        call dlarnv(1, iseed, 1, rr); call dlarnv(1, iseed, 1, ri)
        b_o(i, j) = cmplx(rr(1) * 2.0d0 - 1.0d0, ri(1) * 2.0d0 - 1.0d0, 8)
      end do
    end do
    do idir = 1, ndir
      do j = 1, nrhs
        do i = 1, n
          call dlarnv(1, iseed, 1, rr); call dlarnv(1, iseed, 1, ri)
          x_bar(idir, i, j) = cmplx(rr(1) * 2.0d0 - 1.0d0, ri(1) * 2.0d0 - 1.0d0, 8)
        end do
      end do
    end do
    strict_ok = lapack_strict_check_zptsvx(n, d_o, e_o)
    if (strict_ok) exit
  end do
  if (.not. strict_ok) stop 1

  d = d_o
  e = e_o
  b = b_o
  call zptsvx(fact, n, nrhs, d, e, df, ef, b, ldb, x, ldx, rcond, ferr, berr, work, rwork, info)
  if (info /= 0) stop 0

  bdb = x_bar
  call zptsvx_bv(n, nrhs, df, ef, dd_bv, de_bv, x, bdb, ldx, ldb, info, ndir)
  if (info /= 0) stop 1

  max_ab = 0.0d0
  do idir = 1, ndir
    b_wrk = x_bar(idir, :, :)
    call zptsvx_b(n, nrhs, df, ef, dd_r, ed_r, x, b_wrk, ldx, ldb, info)
    if (info /= 0) stop 1
    err_d = 0.0d0
    do k = 1, n
      err_d = max(err_d, abs(dd_bv(idir, k) - dd_r(k)))
    end do
    err_e = 0.0d0
    do k = 1, nm1
      err_e = max(err_e, abs(de_bv(idir, k) - ed_r(k)))
    end do
    err_b = 0.0d0
    do j = 1, nrhs
      do i = 1, n
        err_b = max(err_b, abs(bdb(idir, i, j) - b_wrk(i, j)))
      end do
    end do
    max_ab = max(max_ab, err_d, err_e, err_b)
  end do
  if (max_ab > fail_tol) suite_ok = .false.

  max_fd = 0.0d0
  do idir = 1, ndir
    do i = 1, n
      call dlarnv(1, iseed, 1, rr)
      d_d(i) = (rr(1) * 2.0d0 - 1.0d0) * 0.08d0
    end do
    do i = 1, nm1
      call dlarnv(1, iseed, 1, rr); call dlarnv(1, iseed, 1, ri)
      e_d(i) = cmplx((rr(1) * 2.0d0 - 1.0d0) * 0.08d0, (ri(1) * 2.0d0 - 1.0d0) * 0.08d0, 8)
    end do
    do j = 1, nrhs
      do i = 1, n
        call dlarnv(1, iseed, 1, rr); call dlarnv(1, iseed, 1, ri)
        b_d(i, j) = cmplx(rr(1) * 2.0d0 - 1.0d0, ri(1) * 2.0d0 - 1.0d0, 8)
      end do
    end do

    b_wrk(:, :) = x_bar(idir, :, :)
    call zptsvx_b(n, nrhs, df, ef, dd_r, ed_r, x, b_wrk, ldx, ldb, info)
    if (info /= 0) stop 0
    bdb(idir, :, :) = b_wrk(:, :)

    vjp_ad = 0.0d0
    do k = 1, n
      vjp_ad = vjp_ad + dd_r(k) * d_d(k)
    end do
    do k = 1, nm1
      vjp_ad = vjp_ad + dble(real(dconjg(ed_r(k)) * e_d(k)))
    end do
    do j = 1, nrhs
      do i = 1, n
        vjp_ad = vjp_ad + dble(real(dconjg(bdb(idir, i, j)) * b_d(i, j)))
      end do
    end do

    d_p = d_o + h * d_d
    e_p = e_o + h * e_d
    b_p = b_o + h * b_d
    call zptsvx(fact, n, nrhs, d_p, e_p, df_w, ef_w, b_p, ldb, x_fd, ldx, rcond, ferr, berr, work, rwork, info_fd)
    if (info_fd /= 0) stop 0
    j_p = 0.0d0
    do j = 1, nrhs
      do i = 1, n
        j_p = j_p + dble(real(dconjg(x_fd(i, j)) * x_bar(idir, i, j)))
      end do
    end do
    d_m = d_o - h * d_d
    e_m = e_o - h * e_d
    b_m = b_o - h * b_d
    call zptsvx(fact, n, nrhs, d_m, e_m, df_w, ef_w, b_m, ldb, x_fd, ldx, rcond, ferr, berr, work, rwork, info_fd)
    if (info_fd /= 0) stop 0
    j_m = 0.0d0
    do j = 1, nrhs
      do i = 1, n
        j_m = j_m + dble(real(dconjg(x_fd(i, j)) * x_bar(idir, i, j)))
      end do
    end do
    vjp_fd = (j_p - j_m) / (2.0d0 * h)
    max_fd = max(max_fd, abs(vjp_fd - vjp_ad) / max(abs(vjp_ad), abs(vjp_fd), 1.0d-12))
  end do
  if (max_fd > fail_tol) suite_ok = .false.

  if (.not. suite_ok) stop 1
  write (*, '(1x,a)') 'PASS.'

  write (*, '(1x,a,es12.4)') 'Max |BV - scalar| err: ', max_ab
  write (*, '(1x,a,es12.4)') 'Max rel err (VJP vs FD): ', max_fd

end program test_zptsvx_bv
