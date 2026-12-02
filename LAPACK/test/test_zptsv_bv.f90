! Vector reverse-mode test for ZPTSV_BV vs ZPTSV_B and FD.
program test_zptsv_bv
  use lapack_linear_test_helpers, only: lapack_strict_check_zptsv
  implicit none

  integer, parameter :: n = 5, nrhs = 2, ldb = n, ndir = 3
  integer, parameter :: nm1 = n - 1
  double precision, parameter :: h = 1.0d-6
  double precision, parameter :: fail_tol = 1.0d-3

  integer, parameter :: strict_mat_max_try = 128
  integer :: strict_try
  logical :: strict_ok

  external :: zptsv, zptsv_b, zptsv_bv
  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
    end subroutine
  end interface

  integer :: info, info_fd, i, j, idir, k
  integer :: iseed(4)
  double precision :: rr(1), ri(1)

  double precision :: d(n)
  complex*16 :: e(nm1), b(ldb, nrhs)
  double precision :: d_orig(n)
  complex*16 :: e_orig(nm1), b_orig(ldb, nrhs)
  double precision :: dd_bv(ndir, n), dd_ref(ndir, n)
  double precision :: dd1(n)
  complex*16 :: ed_bv(ndir, nm1), ed_ref(ndir, nm1)
  complex*16 :: ed1(nm1)
  complex*16 :: bdb(ndir, ldb, nrhs)
  complex*16 :: b_wrk(ldb, nrhs)
  complex*16 :: x_bar(ndir, ldb, nrhs)
  double precision :: d_dir(n)
  complex*16 :: e_dir(nm1), b_dir(ldb, nrhs)
  double precision :: d_plus(n), d_minus(n)
  complex*16 :: e_plus(nm1), e_minus(nm1)
  complex*16 :: b_plus(ldb, nrhs), b_minus(ldb, nrhs)

  double precision :: vjp_ad, vjp_fd, j_plus, j_minus
  double precision :: abs_error, abs_reference, relative_error
  double precision :: err_d, err_e, err_b, max_err_deb, max_err_fd
  logical :: suite_ok

  strict_ok = .false.
  do strict_try = 1, strict_mat_max_try
    iseed = (/2761, MOD(182+(42 + strict_try - 1)*7, 4096), MOD(2770+(42 + strict_try - 1)*13, 4096), 2*MOD(1441+(42 + strict_try - 1)*19, 2048)+1/)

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

    do idir = 1, ndir
      do j = 1, nrhs
        do i = 1, n
          call dlarnv(1, iseed, 1, rr); call dlarnv(1, iseed, 1, ri)
          x_bar(idir, i, j) = cmplx(rr(1) * 2.0d0 - 1.0d0, ri(1) * 2.0d0 - 1.0d0, 8)
        end do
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

  suite_ok = .true.

  bdb = x_bar
  call zptsv_bv(n, nrhs, d, dd_bv, e, ed_bv, b, bdb, ldb, info, ndir)
  if (info /= 0) stop 1

  max_err_deb = 0.0d0
  do idir = 1, ndir
    b_wrk(:, :) = x_bar(idir, :, :)
    call zptsv_b(n, nrhs, d, dd1, e, ed1, b, b_wrk, ldb, info)
    if (info /= 0) stop 1
    dd_ref(idir, 1:n) = dd1(1:n)
    ed_ref(idir, 1:nm1) = ed1(1:nm1)
    err_d = 0.0d0
    err_e = 0.0d0
    err_b = 0.0d0
    do k = 1, n
      err_d = max(err_d, abs(dd_bv(idir, k) - dd_ref(idir, k)))
    end do
    do k = 1, nm1
      err_e = max(err_e, abs(ed_bv(idir, k) - ed_ref(idir, k)))
    end do
    do j = 1, nrhs
      do i = 1, n
        err_b = max(err_b, abs(bdb(idir, i, j) - b_wrk(i, j)))
      end do
    end do
    max_err_deb = max(max_err_deb, err_d, err_e, err_b)
  end do
  if (max_err_deb > fail_tol) suite_ok = .false.

  max_err_fd = 0.0d0
  do idir = 1, ndir
    do k = 1, n
      call dlarnv(1, iseed, 1, rr)
      d_dir(k) = (rr(1) * 2.0d0 - 1.0d0) * 0.1d0
    end do
    do k = 1, nm1
      call dlarnv(1, iseed, 1, rr); call dlarnv(1, iseed, 1, ri)
      e_dir(k) = cmplx((rr(1) * 2.0d0 - 1.0d0) * 0.1d0, (ri(1) * 2.0d0 - 1.0d0) * 0.1d0, 8)
    end do
    do j = 1, nrhs
      do i = 1, n
        call dlarnv(1, iseed, 1, rr); call dlarnv(1, iseed, 1, ri)
        b_dir(i, j) = cmplx(rr(1) * 2.0d0 - 1.0d0, ri(1) * 2.0d0 - 1.0d0, 8)
      end do
    end do

    b_wrk(:, :) = x_bar(idir, :, :)
    call zptsv_b(n, nrhs, d, dd1, e, ed1, b, b_wrk, ldb, info)
    if (info /= 0) stop 0
    bdb(idir, :, :) = b_wrk(:, :)
    dd_ref(idir, 1:n) = dd1(1:n)
    ed_ref(idir, 1:nm1) = ed1(1:nm1)

    vjp_ad = 0.0d0
    do k = 1, n
      vjp_ad = vjp_ad + dd1(k) * d_dir(k)
    end do
    do k = 1, nm1
      vjp_ad = vjp_ad + dble(real(dconjg(ed1(k)) * e_dir(k)))
    end do
    do j = 1, nrhs
      do i = 1, n
        vjp_ad = vjp_ad + dble(real(dconjg(bdb(idir, i, j)) * b_dir(i, j)))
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
        j_plus = j_plus + dble(real(dconjg(b_plus(i, j)) * x_bar(idir, i, j)))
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
end program test_zptsv_bv
