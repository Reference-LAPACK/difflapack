! Vector reverse-mode test for DGTSV_BV vs per-direction DGTSV_B and vs FD.
program test_dgtsv_bv
  use lapack_linear_test_helpers, only: lapack_strict_check_dgtsv
  implicit none

  integer, parameter :: n = 5, nrhs = 2, ldb = n, ndir = 3
  integer, parameter :: nm1 = n - 1
  integer, parameter :: nm2 = max(1, n - 2)
  double precision, parameter :: h = 1.0d-6
  double precision, parameter :: fail_tol = 1.0d-3

  integer, parameter :: strict_mat_max_try = 128
  integer :: strict_try
  logical :: strict_ok

  external :: dgtsv, dgttrf, dgttrs, dgtsv_b, dgtsv_bv
  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
    end subroutine
  end interface

  integer :: info, info_fd, i, j, idir, k
  integer :: ipiv(n), iseed(4)
  double precision :: rval(1)

  double precision :: dl(nm1), d(n), du(nm1), du2(nm2), b(ldb, nrhs)
  double precision :: dl_orig(nm1), d_orig(n), du_orig(nm1), b_orig(ldb, nrhs)
  double precision :: ddl_bv(ndir, nm1), dd_bv(ndir, n), ddu_bv(ndir, nm1)
  double precision :: ddl_ref(ndir, nm1), dd_ref(ndir, n), ddu_ref(ndir, nm1)
  double precision :: dd_tmp(n)
  double precision :: b_wrk(ldb, nrhs)
  double precision :: bdb(ndir, ldb, nrhs)
  double precision :: x_bar(ndir, ldb, nrhs)

  double precision :: dl_dir(nm1), d_dir(n), du_dir(nm1), b_dir(ldb, nrhs)
  double precision :: dl_plus(nm1), dl_minus(nm1), d_plus(n), d_minus(n)
  double precision :: du_plus(nm1), du_minus(nm1)
  double precision :: b_plus(ldb, nrhs), b_minus(ldb, nrhs)

  double precision :: vjp_ad, vjp_fd, j_plus, j_minus
  double precision :: abs_error, abs_reference, relative_error
  double precision :: err_dl, err_d, err_du, err_b, max_err_deb, max_err_fd
  logical :: suite_ok

  write (*, '(1x,a)') '========================================'
  write (*, '(1x,a)') 'Testing DGTSV_BV (vector reverse)'
  write (*, '(1x,a)') '========================================'

  strict_ok = .false.
  do strict_try = 1, strict_mat_max_try
    iseed = (/3791, MOD(1320+(42 + strict_try - 1)*7, 4096), MOD(2482+(42 + strict_try - 1)*13, 4096), 2*MOD(1471+(42 + strict_try - 1)*19, 2048)+1/)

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

    do idir = 1, ndir
      do j = 1, nrhs
        do i = 1, n
          call dlarnv(1, iseed, 1, rval)
          x_bar(idir, i, j) = rval(1) * 2.0d0 - 1.0d0
        end do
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

  suite_ok = .true.

  bdb = x_bar
  call dgtsv_bv(n, nrhs, dl, ddl_bv, d, dd_bv, du, ddu_bv, du2, ipiv, b, bdb, ldb, info, ndir)
  if (info /= 0) then
    write (*, *) 'FAIL: DGTSV_BV returned info = ', info
    stop 1
  end if

  max_err_deb = 0.0d0
  do idir = 1, ndir
    b_wrk(:, :) = x_bar(idir, :, :)
    dd_tmp(:) = 0.0d0
    call dgtsv_b(n, nrhs, dl, ddl_ref(idir, :), d, dd_tmp, du, ddu_ref(idir, :), &
         du2, ipiv, b, b_wrk, ldb, info)
    dd_ref(idir, :) = dd_tmp(:)
    if (info /= 0) then
      write (*, *) 'FAIL: DGTSV_B ref info = ', info
      stop 1
    end if
    err_dl = 0.0d0
    err_d = 0.0d0
    err_du = 0.0d0
    err_b = 0.0d0
    do k = 1, nm1
      err_dl = max(err_dl, abs(ddl_bv(idir, k) - ddl_ref(idir, k)))
      err_du = max(err_du, abs(ddu_bv(idir, k) - ddu_ref(idir, k)))
    end do
    do k = 1, n
      err_d = max(err_d, abs(dd_bv(idir, k) - dd_ref(idir, k)))
    end do
    do j = 1, nrhs
      do i = 1, n
        err_b = max(err_b, abs(bdb(idir, i, j) - b_wrk(i, j)))
      end do
    end do
    max_err_deb = max(max_err_deb, err_dl, err_d, err_du, err_b)
  end do

  write (*, '(1x,a,es12.4)') 'Max |BV - scalar B| (DL/D/DU/B bar): ', max_err_deb
  if (max_err_deb > fail_tol) then
    write (*, *) 'FAIL: DGTSV_BV does not match DGTSV_B per direction'
    suite_ok = .false.
  end if

  max_err_fd = 0.0d0
  do idir = 1, ndir
    do k = 1, nm1
      call dlarnv(1, iseed, 1, rval)
      dl_dir(k) = (rval(1) * 2.0d0 - 1.0d0) * 0.08d0
      call dlarnv(1, iseed, 1, rval)
      du_dir(k) = (rval(1) * 2.0d0 - 1.0d0) * 0.08d0
    end do
    do k = 1, n
      call dlarnv(1, iseed, 1, rval)
      d_dir(k) = (rval(1) * 2.0d0 - 1.0d0) * 0.08d0
    end do
    do j = 1, nrhs
      do i = 1, n
        call dlarnv(1, iseed, 1, rval)
        b_dir(i, j) = rval(1) * 2.0d0 - 1.0d0
      end do
    end do

    bdb(idir, :, :) = x_bar(idir, :, :)
    b_wrk(:, :) = bdb(idir, :, :)
    dd_tmp(:) = 0.0d0
    call dgtsv_b(n, nrhs, dl, ddl_ref(idir, :), d, dd_tmp, du, ddu_ref(idir, :), &
         du2, ipiv, b, b_wrk, ldb, info)
    bdb(idir, :, :) = b_wrk(:, :)
    dd_ref(idir, :) = dd_tmp(:)
    if (info /= 0) then
      write (*, *) 'SKIP: DGTSV_B for FD prep info = ', info
      stop 0
    end if

    vjp_ad = 0.0d0
    do k = 1, nm1
      vjp_ad = vjp_ad + ddl_ref(idir, k) * dl_dir(k) + ddu_ref(idir, k) * du_dir(k)
    end do
    do k = 1, n
      vjp_ad = vjp_ad + dd_ref(idir, k) * d_dir(k)
    end do
    do j = 1, nrhs
      do i = 1, n
        vjp_ad = vjp_ad + bdb(idir, i, j) * b_dir(i, j)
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
        j_plus = j_plus + b_plus(i, j) * x_bar(idir, i, j)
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
        j_minus = j_minus + b_minus(i, j) * x_bar(idir, i, j)
      end do
    end do

    vjp_fd = (j_plus - j_minus) / (2.0d0 * h)
    abs_error = abs(vjp_fd - vjp_ad)
    abs_reference = max(abs(vjp_ad), abs(vjp_fd), 1.0d-12)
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

  write (*, '(1x,a)') 'PASS: DGTSV_BV matches DGTSV_B and FD checks.'
end program test_dgtsv_bv
