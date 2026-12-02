! Vector reverse test for DPOTRS_BV vs per-direction DPOTRS_B and vs FD.
program test_dpotrs_bv
  use lapack_linear_test_helpers, only: lapack_strict_check_dposv
  implicit none

  integer, parameter :: n = 5, nrhs = 2, lda = n, ldb = n, ndir = 3
  double precision, parameter :: h = 1.0d-6
  double precision, parameter :: fail_tol = 1.0d-3

  character(len=1) :: uplo
  integer :: iup

  integer, parameter :: strict_mat_max_try = 128
  integer :: strict_try
  logical :: strict_ok

  external :: dpotrf, dpotrs, dpotrs_b, dpotrs_bv, dposv
  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
    end subroutine
  end interface

  integer :: info, info_fd, i, j, idir
  integer :: iseed(4)
  double precision :: rval(1)

  double precision :: a(lda, n), b(ldb, nrhs)
  double precision :: a_orig(lda, n), b_orig(ldb, nrhs)
  double precision :: adb_bv(ndir, lda, n), bdb(ndir, ldb, nrhs)
  double precision :: adb_tmp(lda, n)
  double precision :: adb_ref(ndir, lda, n)
  double precision :: b_wrk(ldb, nrhs)
  double precision :: x_bar(ndir, ldb, nrhs)

  double precision :: a_dir(lda, n), b_dir(ldb, nrhs)
  double precision :: a_plus(lda, n), a_minus(lda, n)
  double precision :: b_plus(ldb, nrhs), b_minus(ldb, nrhs)

  double precision :: vjp_ad, vjp_fd, j_plus, j_minus
  double precision :: abs_error, abs_reference, relative_error
  double precision :: err_a, err_b, max_err_ab, max_err_fd
  logical :: suite_ok

  write (*, '(1x,a)') '========================================'
  write (*, '(1x,a)') 'Testing DPOTRS_BV (vector reverse)'
  write (*, '(1x,a)') '========================================'

  do iup = 1, 2
    if (iup == 1) then
      uplo = 'L'
    else
      uplo = 'U'
    end if
    write (*, '(1x,a,1x,a)') 'UPLO =', uplo

    strict_ok = .false.
    do strict_try = 1, strict_mat_max_try
      iseed = (/2370, MOD(3301+(42 + strict_try - 1)*7, 4096), MOD(1607+(42 + strict_try - 1)*13, 4096), 2*MOD(235+(42 + strict_try - 1)*19, 2048)+1/)

    do j = 1, n
      do i = 1, j
        call dlarnv(1, iseed, 1, rval)
        a_orig(i, j) = (rval(1) * 2.0d0 - 1.0d0) * 0.3d0
      end do
    end do
    do j = 1, n
      do i = j + 1, n
        a_orig(i, j) = a_orig(j, i)
      end do
      a_orig(j, j) = a_orig(j, j) + dble(n)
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

      strict_ok = lapack_strict_check_dposv(n, a_orig, lda)
      if (strict_ok) exit
    end do
    if (.not. strict_ok) then
      write (*, *) 'FAIL: strict matrix check (DPOSV) exhausted tries, UPLO =', uplo
      stop 1
    end if

    a = a_orig
    call dpotrf(uplo, n, a, lda, info)
    if (info /= 0) then
      write (*, *) 'SKIP: DPOTRF info = ', info
      stop 0
    end if
    b = b_orig
    call dpotrs(uplo, n, nrhs, a, lda, b, ldb, info)
    if (info /= 0) then
      write (*, *) 'SKIP: DPOTRS info = ', info
      stop 0
    end if

  suite_ok = .true.

  bdb = x_bar
  call dpotrs_bv(uplo, n, nrhs, a, adb_bv, lda, b, bdb, ldb, info, ndir)
  if (info /= 0) then
    write (*, *) 'FAIL: DPOTRS_BV returned info = ', info
    stop 1
  end if

  max_err_ab = 0.0d0
  do idir = 1, ndir
    b_wrk(:, :) = x_bar(idir, :, :)
    adb_tmp(:, :) = 0.0d0
    call dpotrs_b(uplo, n, nrhs, a, adb_tmp, lda, b, b_wrk, ldb, info)
    if (info /= 0) then
      write (*, *) 'FAIL: DPOTRS_B ref info = ', info
      stop 1
    end if
    adb_ref(idir, :, :) = adb_tmp(:, :)
    err_a = 0.0d0
    err_b = 0.0d0
    do j = 1, n
      do i = 1, n
        err_a = max(err_a, abs(adb_bv(idir, i, j) - adb_ref(idir, i, j)))
      end do
    end do
    do j = 1, nrhs
      do i = 1, n
        err_b = max(err_b, abs(bdb(idir, i, j) - b_wrk(i, j)))
      end do
    end do
    max_err_ab = max(max_err_ab, err_a, err_b)
  end do

  write (*, '(1x,a,es12.4)') 'Max |BV - scalar B| (A_bar and B_bar): ', max_err_ab
  if (max_err_ab > fail_tol) then
    write (*, *) 'FAIL: DPOTRS_BV does not match DPOTRS_B per direction'
    suite_ok = .false.
  end if

  max_err_fd = 0.0d0
  do idir = 1, ndir
    do j = 1, n
      do i = 1, j
        call dlarnv(1, iseed, 1, rval)
        a_dir(i, j) = rval(1) * 2.0d0 - 1.0d0
      end do
    end do
    do j = 1, n
      do i = j + 1, n
        a_dir(i, j) = a_dir(j, i)
      end do
    end do
    do j = 1, nrhs
      do i = 1, n
        call dlarnv(1, iseed, 1, rval)
        b_dir(i, j) = rval(1) * 2.0d0 - 1.0d0
      end do
    end do

    bdb(idir, :, :) = x_bar(idir, :, :)
    adb_tmp(:, :) = 0.0d0
    b_wrk(:, :) = bdb(idir, :, :)
    call dpotrs_b(uplo, n, nrhs, a, adb_tmp, lda, b, b_wrk, ldb, info)
    if (info /= 0) then
      write (*, *) 'SKIP: DPOTRS_B for FD prep info = ', info
      stop 0
    end if
    adb_ref(idir, :, :) = adb_tmp(:, :)
    bdb(idir, :, :) = b_wrk(:, :)

    vjp_ad = 0.0d0
    do j = 1, n
      do i = 1, n
        vjp_ad = vjp_ad + adb_ref(idir, i, j) * a_dir(i, j)
      end do
    end do
    do j = 1, nrhs
      do i = 1, n
        vjp_ad = vjp_ad + bdb(idir, i, j) * b_dir(i, j)
      end do
    end do

    a_plus = a_orig + h * a_dir
    b_plus = b_orig + h * b_dir
    call dposv(uplo, n, nrhs, a_plus, lda, b_plus, ldb, info_fd)
    if (info_fd /= 0) then
      write (*, *) 'SKIP: DPOSV (+h) info = ', info_fd
      stop 0
    end if
    j_plus = 0.0d0
    do j = 1, nrhs
      do i = 1, n
        j_plus = j_plus + b_plus(i, j) * x_bar(idir, i, j)
      end do
    end do

    a_minus = a_orig - h * a_dir
    b_minus = b_orig - h * b_dir
    call dposv(uplo, n, nrhs, a_minus, lda, b_minus, ldb, info_fd)
    if (info_fd /= 0) then
      write (*, *) 'SKIP: DPOSV (-h) info = ', info_fd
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

    write (*, '(1x,a)') 'PASS: DPOTRS_BV matches DPOTRS_B and FD checks.'
  end do
end program test_dpotrs_bv
