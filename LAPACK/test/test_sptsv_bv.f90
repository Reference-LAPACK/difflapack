! Vector reverse-mode test for SPTSV_BV vs per-direction SPTSV_B and vs FD.
program test_sptsv_bv
  use lapack_linear_test_helpers, only: lapack_strict_check_sptsv
  implicit none

  integer, parameter :: n = 5, nrhs = 2, ldb = n, ndir = 3
  integer, parameter :: nm1 = n - 1
  real, parameter :: h = 1.0e-3
  ! fail_tol (BV parity + FD): SP tridiagonal FD slightly noisier than dense; see diff-lapack/docs/LINEAR_SOLVERS.md.
  real, parameter :: fail_tol = 1.5e-2

  integer, parameter :: strict_mat_max_try = 128
  integer :: strict_try
  logical :: strict_ok

  external :: sptsv, sptsv_b, sptsv_bv
  interface
    subroutine slarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      real, intent(out) :: x(*)
    end subroutine
  end interface

  integer :: info, info_fd, i, j, idir, k
  integer :: iseed(4)
  real :: rval(1)

  real :: d(n), e(nm1), b(ldb, nrhs)
  real :: d_orig(n), e_orig(nm1), b_orig(ldb, nrhs)
  real :: dd_bv(ndir, n), ed_bv(ndir, nm1), bdb(ndir, ldb, nrhs)
  real :: dd_ref(ndir, n), ed_ref(ndir, nm1)
  real :: dd1(n), ed1(nm1)
  real :: b_wrk(ldb, nrhs)
  real :: x_bar(ndir, ldb, nrhs)

  real :: d_dir(n), e_dir(nm1), b_dir(ldb, nrhs)
  real :: d_plus(n), d_minus(n), e_plus(nm1), e_minus(nm1)
  real :: b_plus(ldb, nrhs), b_minus(ldb, nrhs)

  real :: vjp_ad, vjp_fd, j_plus, j_minus
  real :: abs_error, abs_reference, relative_error
  real :: err_d, err_e, err_b, max_err_deb, max_err_fd
  logical :: suite_ok

  write (*, '(1x,a)') '========================================'
  write (*, '(1x,a)') 'Testing SPTSV_BV (vector reverse)'
  write (*, '(1x,a)') '========================================'

  strict_ok = .false.
  do strict_try = 1, strict_mat_max_try
    iseed = (/488, MOD(671+(42 + strict_try - 1)*7, 4096), MOD(2937+(42 + strict_try - 1)*13, 4096), 2*MOD(1678+(42 + strict_try - 1)*19, 2048)+1/)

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

    do idir = 1, ndir
      do j = 1, nrhs
        do i = 1, n
          call slarnv(1, iseed, 1, rval)
          x_bar(idir, i, j) = rval(1) * 2.0e0 - 1.0e0
        end do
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

  suite_ok = .true.

  bdb = x_bar
  call sptsv_bv(n, nrhs, d, dd_bv, e, ed_bv, b, bdb, ldb, info, ndir)
  if (info /= 0) then
    write (*, *) 'FAIL: SPTSV_BV returned info = ', info
    stop 1
  end if

  max_err_deb = 0.0e0
  do idir = 1, ndir
    b_wrk(:, :) = x_bar(idir, :, :)
    call sptsv_b(n, nrhs, d, dd1, e, ed1, b, b_wrk, ldb, info)
    if (info /= 0) then
      write (*, *) 'FAIL: SPTSV_B ref info = ', info
      stop 1
    end if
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

  write (*, '(1x,a,es12.4)') 'Max |BV - scalar B| (D_bar, E_bar, B_bar): ', max_err_deb
  if (max_err_deb > fail_tol) then
    write (*, *) 'FAIL: SPTSV_BV does not match SPTSV_B per direction'
    suite_ok = .false.
  end if

  max_err_fd = 0.0e0
  do idir = 1, ndir
    do k = 1, n
      call slarnv(1, iseed, 1, rval)
      d_dir(k) = (rval(1) * 2.0e0 - 1.0e0) * 0.1e0
    end do
    do k = 1, nm1
      call slarnv(1, iseed, 1, rval)
      e_dir(k) = (rval(1) * 2.0e0 - 1.0e0) * 0.1e0
    end do
    do j = 1, nrhs
      do i = 1, n
        call slarnv(1, iseed, 1, rval)
        b_dir(i, j) = rval(1) * 2.0e0 - 1.0e0
      end do
    end do

    b_wrk(:, :) = x_bar(idir, :, :)
    call sptsv_b(n, nrhs, d, dd1, e, ed1, b, b_wrk, ldb, info)
    if (info /= 0) then
      write (*, *) 'SKIP: SPTSV_B for FD prep info = ', info
      stop 0
    end if
    dd_ref(idir, 1:n) = dd1(1:n)
    ed_ref(idir, 1:nm1) = ed1(1:nm1)
    bdb(idir, :, :) = b_wrk(:, :)

    vjp_ad = 0.0e0
    do k = 1, n
      vjp_ad = vjp_ad + dd1(k) * d_dir(k)
    end do
    do k = 1, nm1
      vjp_ad = vjp_ad + ed1(k) * e_dir(k)
    end do
    do j = 1, nrhs
      do i = 1, n
        vjp_ad = vjp_ad + bdb(idir, i, j) * b_dir(i, j)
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
        j_plus = j_plus + b_plus(i, j) * x_bar(idir, i, j)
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
        j_minus = j_minus + b_minus(i, j) * x_bar(idir, i, j)
      end do
    end do

    vjp_fd = (j_plus - j_minus) / (2.0e0 * h)
    abs_error = abs(vjp_fd - vjp_ad)
    abs_reference = max(abs(vjp_ad), abs(vjp_fd), 1.0e-6)
    relative_error = abs_error / abs_reference
    max_err_fd = max(max_err_fd, relative_error)
  end do

  write (*, '(1x,a,es12.4)') 'Max relative error VJP vs FD (per idir): ', max_err_fd
  if (max_err_fd > fail_tol) then
    write (*, *) 'FAIL: VJP vs FD mismatch'
    suite_ok = .false.
  end if

  if (.not. suite_ok) then
    stop 1
  end if

  write (*, '(1x,a)') 'PASS: SPTSV_BV matches SPTSV_B and FD checks.'
end program test_sptsv_bv
