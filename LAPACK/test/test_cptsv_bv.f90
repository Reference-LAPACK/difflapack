! Vector reverse-mode test for CPTSV_BV vs CPTSV_B and FD.
program test_cptsv_bv
  use lapack_linear_test_helpers, only: lapack_strict_check_cptsv
  implicit none

  integer, parameter :: n = 5, nrhs = 2, ldb = n, ndir = 3
  integer, parameter :: nm1 = n - 1
  real, parameter :: h = 1.0e-3
  real, parameter :: fail_tol = 5.0e-2

  integer, parameter :: strict_mat_max_try = 128
  integer :: strict_try
  logical :: strict_ok

  external :: cptsv, cptsv_b, cptsv_bv
  interface
    subroutine slarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      real, intent(out) :: x(*)
    end subroutine
  end interface

  integer :: info, info_fd, i, j, idir, k
  integer :: iseed(4)
  real :: rr(1), ri(1)

  real :: d(n)
  complex :: e(nm1), b(ldb, nrhs)
  real :: d_orig(n)
  complex :: e_orig(nm1), b_orig(ldb, nrhs)
  real :: dd_bv(ndir, n), dd_ref(ndir, n)
  real :: dd1(n)
  complex :: ed_bv(ndir, nm1), ed_ref(ndir, nm1)
  complex :: ed1(nm1)
  complex :: bdb(ndir, ldb, nrhs)
  complex :: b_wrk(ldb, nrhs)
  complex :: x_bar(ndir, ldb, nrhs)
  real :: d_dir(n)
  complex :: e_dir(nm1), b_dir(ldb, nrhs)
  real :: d_plus(n), d_minus(n)
  complex :: e_plus(nm1), e_minus(nm1)
  complex :: b_plus(ldb, nrhs), b_minus(ldb, nrhs)

  real :: vjp_ad, vjp_fd, j_plus, j_minus
  real :: abs_error, abs_reference, relative_error
  real :: err_d, err_e, err_b, max_err_deb, max_err_fd
  logical :: suite_ok

  strict_ok = .false.
  do strict_try = 1, strict_mat_max_try
    iseed = (/2026, MOD(3217+(42 + strict_try - 1)*7, 4096), MOD(2810+(42 + strict_try - 1)*13, 4096), 2*MOD(398+(42 + strict_try - 1)*19, 2048)+1/)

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

    do idir = 1, ndir
      do j = 1, nrhs
        do i = 1, n
          call slarnv(1, iseed, 1, rr); call slarnv(1, iseed, 1, ri)
          x_bar(idir, i, j) = cmplx(rr(1) * 2.0e0 - 1.0e0, ri(1) * 2.0e0 - 1.0e0, 4)
        end do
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

  suite_ok = .true.

  bdb = x_bar
  call cptsv_bv(n, nrhs, d, dd_bv, e, ed_bv, b, bdb, ldb, info, ndir)
  if (info /= 0) stop 1

  max_err_deb = 0.0e0
  do idir = 1, ndir
    b_wrk(:, :) = x_bar(idir, :, :)
    call cptsv_b(n, nrhs, d, dd1, e, ed1, b, b_wrk, ldb, info)
    if (info /= 0) stop 1
    dd_ref(idir, 1:n) = dd1(1:n)
    ed_ref(idir, 1:nm1) = ed1(1:nm1)
    err_d = 0.0e0
    err_e = 0.0e0
    err_b = 0.0e0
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

  max_err_fd = 0.0e0
  do idir = 1, ndir
    do k = 1, n
      call slarnv(1, iseed, 1, rr)
      d_dir(k) = (rr(1) * 2.0e0 - 1.0e0) * 0.1e0
    end do
    do k = 1, nm1
      call slarnv(1, iseed, 1, rr); call slarnv(1, iseed, 1, ri)
      e_dir(k) = cmplx((rr(1) * 2.0e0 - 1.0e0) * 0.1e0, (ri(1) * 2.0e0 - 1.0e0) * 0.1e0, 4)
    end do
    do j = 1, nrhs
      do i = 1, n
        call slarnv(1, iseed, 1, rr); call slarnv(1, iseed, 1, ri)
        b_dir(i, j) = cmplx(rr(1) * 2.0e0 - 1.0e0, ri(1) * 2.0e0 - 1.0e0, 4)
      end do
    end do

    b_wrk(:, :) = x_bar(idir, :, :)
    call cptsv_b(n, nrhs, d, dd1, e, ed1, b, b_wrk, ldb, info)
    if (info /= 0) stop 0
    bdb(idir, :, :) = b_wrk(:, :)
    dd_ref(idir, 1:n) = dd1(1:n)
    ed_ref(idir, 1:nm1) = ed1(1:nm1)

    vjp_ad = 0.0e0
    do k = 1, n
      vjp_ad = vjp_ad + dd1(k) * d_dir(k)
    end do
    do k = 1, nm1
      vjp_ad = vjp_ad + real(real(conjg(ed1(k)) * e_dir(k)))
    end do
    do j = 1, nrhs
      do i = 1, n
        vjp_ad = vjp_ad + real(real(conjg(bdb(idir, i, j)) * b_dir(i, j)))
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
        j_plus = j_plus + real(real(conjg(b_plus(i, j)) * x_bar(idir, i, j)))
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
        j_minus = j_minus + real(real(conjg(b_minus(i, j)) * x_bar(idir, i, j)))
      end do
    end do

    vjp_fd = (j_plus - j_minus) / (2.0e0 * h)
    abs_error = abs(vjp_fd - vjp_ad)
    abs_reference = max(abs(vjp_ad), abs(vjp_fd), 1.0e-12)
    relative_error = abs_error / abs_reference
    max_err_fd = max(max_err_fd, relative_error)
  end do
  if (max_err_fd > fail_tol) suite_ok = .false.


  write (*, '(1x,a,es12.4)') 'Max rel err (VJP vs FD): ', max_err_fd

  if (.not. suite_ok) stop 1
end program test_cptsv_bv
