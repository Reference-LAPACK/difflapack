! Vector reverse-mode test for ZGTSV_BV vs ZGTSV_B and FD.
program test_zgtsv_bv
  use lapack_linear_test_helpers, only: lapack_strict_check_zgtsv
  implicit none

  integer, parameter :: n = 5, nrhs = 2, ldb = n, ndir = 3
  integer, parameter :: nm1 = n - 1
  integer, parameter :: nm2 = max(1, n - 2)
  double precision, parameter :: h = 1.0d-6
  double precision, parameter :: fail_tol = 1.0d-3

  integer, parameter :: strict_mat_max_try = 128
  integer :: strict_try
  logical :: strict_ok

  external :: zgtsv, zgttrf, zgttrs, zgtsv_b, zgtsv_bv
  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
    end subroutine
  end interface

  integer :: info, info_fd, i, j, idir, k
  integer :: ipiv(n), iseed(4)
  double precision :: rr(1), ri(1)

  complex*16 :: dl(nm1), d(n), du(nm1), du2(nm2), b(ldb, nrhs)
  complex*16 :: dl_orig(nm1), d_orig(n), du_orig(nm1), b_orig(ldb, nrhs)
  complex*16 :: ddl_bv(ndir, nm1), dd_bv(ndir, n), ddu_bv(ndir, nm1)
  complex*16 :: ddl_ref(ndir, nm1), dd_ref(ndir, n), ddu_ref(ndir, nm1)
  complex*16 :: bdb(ndir, ldb, nrhs)
  complex*16 :: b_wrk(ldb, nrhs)
  complex*16 :: x_bar(ndir, ldb, nrhs)
  complex*16 :: dd_tmp(n)
  complex*16 :: dl_dir(nm1), d_dir(n), du_dir(nm1), b_dir(ldb, nrhs)
  complex*16 :: dl_plus(nm1), dl_minus(nm1), d_plus(n), d_minus(n)
  complex*16 :: du_plus(nm1), du_minus(nm1)
  complex*16 :: b_plus(ldb, nrhs), b_minus(ldb, nrhs)

  double precision :: vjp_ad, vjp_fd, j_plus, j_minus
  double precision :: abs_error, abs_reference, relative_error
  double precision :: err_dl, err_dd, err_du, err_b, max_err_all, max_err_fd
  logical :: suite_ok

  strict_ok = .false.
  do strict_try = 1, strict_mat_max_try
    iseed = (/127, MOD(3386+(42 + strict_try - 1)*7, 4096), MOD(3437+(42 + strict_try - 1)*13, 4096), 2*MOD(843+(42 + strict_try - 1)*19, 2048)+1/)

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

  suite_ok = .true.

  bdb = x_bar
  call zgtsv_bv(n, nrhs, dl, ddl_bv, d, dd_bv, du, ddu_bv, du2, ipiv, b, bdb, ldb, info, ndir)
  if (info /= 0) stop 1

  max_err_all = 0.0d0
  do idir = 1, ndir
    b_wrk(:, :) = x_bar(idir, :, :)
    call zgtsv_b(n, nrhs, dl, ddl_ref(idir, :), d, dd_ref(idir, :), du, ddu_ref(idir, :), du2, ipiv, b, b_wrk, ldb, info)
    if (info /= 0) stop 1
    err_dl = 0.0d0
    err_dd = 0.0d0
    err_du = 0.0d0
    err_b = 0.0d0
    do k = 1, nm1
      err_dl = max(err_dl, abs(ddl_bv(idir, k) - ddl_ref(idir, k)))
      err_du = max(err_du, abs(ddu_bv(idir, k) - ddu_ref(idir, k)))
    end do
    do k = 1, n
      err_dd = max(err_dd, abs(dd_bv(idir, k) - dd_ref(idir, k)))
    end do
    do j = 1, nrhs
      do i = 1, n
        err_b = max(err_b, abs(bdb(idir, i, j) - b_wrk(i, j)))
      end do
    end do
    max_err_all = max(max_err_all, err_dl, err_dd, err_du, err_b)
  end do
  if (max_err_all > fail_tol) suite_ok = .false.

  max_err_fd = 0.0d0
  do idir = 1, ndir
    do k = 1, nm1
      call dlarnv(1, iseed, 1, rr); call dlarnv(1, iseed, 1, ri)
      dl_dir(k) = cmplx((rr(1) * 2.0d0 - 1.0d0) * 0.08d0, (ri(1) * 2.0d0 - 1.0d0) * 0.08d0, 8)
      call dlarnv(1, iseed, 1, rr); call dlarnv(1, iseed, 1, ri)
      du_dir(k) = cmplx((rr(1) * 2.0d0 - 1.0d0) * 0.08d0, (ri(1) * 2.0d0 - 1.0d0) * 0.08d0, 8)
    end do
    do k = 1, n
      call dlarnv(1, iseed, 1, rr); call dlarnv(1, iseed, 1, ri)
      d_dir(k) = cmplx((rr(1) * 2.0d0 - 1.0d0) * 0.08d0, (ri(1) * 2.0d0 - 1.0d0) * 0.08d0, 8)
    end do
    do j = 1, nrhs
      do i = 1, n
        call dlarnv(1, iseed, 1, rr); call dlarnv(1, iseed, 1, ri)
        b_dir(i, j) = cmplx(rr(1) * 2.0d0 - 1.0d0, ri(1) * 2.0d0 - 1.0d0, 8)
      end do
    end do

    bdb(idir, :, :) = x_bar(idir, :, :)
    b_wrk(:, :) = bdb(idir, :, :)
    dd_tmp(:) = (0.0d0, 0.0d0)
    call zgtsv_b(n, nrhs, dl, ddl_ref(idir, :), d, dd_tmp, du, ddu_ref(idir, :), du2, ipiv, b, b_wrk, ldb, info)
    bdb(idir, :, :) = b_wrk(:, :)
    dd_ref(idir, :) = dd_tmp(:)
    if (info /= 0) stop 0

    vjp_ad = 0.0d0
    do k = 1, nm1
      vjp_ad = vjp_ad + dble(real(dconjg(ddl_ref(idir, k)) * dl_dir(k) + dconjg(ddu_ref(idir, k)) * du_dir(k)))
    end do
    do k = 1, n
      vjp_ad = vjp_ad + dble(real(dconjg(dd_ref(idir, k)) * d_dir(k)))
    end do
    do j = 1, nrhs
      do i = 1, n
        vjp_ad = vjp_ad + dble(real(dconjg(bdb(idir, i, j)) * b_dir(i, j)))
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
        j_plus = j_plus + dble(real(dconjg(b_plus(i, j)) * x_bar(idir, i, j)))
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
        j_minus = j_minus + dble(real(dconjg(b_minus(i, j)) * x_bar(idir, i, j)))
      end do
    end do

    vjp_fd = (j_plus - j_minus) / (2.0d0 * h)
    abs_error = abs(vjp_fd - vjp_ad)
    abs_reference = max(abs(vjp_ad), abs(vjp_fd), 1.0d-12)
    relative_error = abs_error / abs_reference
    max_err_fd = max(max_err_fd, relative_error)
  end do
  if (max_err_fd > fail_tol) suite_ok = .false.


  write (*, '(1x,a,es12.4)') 'Max rel err (VJP vs FD): ', max_err_fd

  if (.not. suite_ok) stop 1
end program test_zgtsv_bv
