! Vector reverse test for SGETRS_BV vs per-direction SGETRS_B and vs FD (TRANS='N' and 'T').
program test_sgetrs_bv
  use lapack_linear_test_helpers, only: lapack_strict_check_sgesv
  implicit none

  integer, parameter :: n = 5, nrhs = 2, lda = n, ldb = n, ndir = 3
  real, parameter :: h = 1.0e-3
  real, parameter :: fail_tol_ab = 3.0e-3

  integer, parameter :: strict_mat_max_try = 128
  integer :: strict_try
  logical :: strict_ok

  external :: sgetrf, sgetrs, sgetrs_b, sgetrs_bv
  interface
    subroutine slarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      real, intent(out) :: x(*)
    end subroutine
  end interface

  integer :: info, info_fd, i, j, idir, itrans
  character(len=1) :: trans
  integer :: ipiv(n), ipiv_fd(n), iseed(4)
  real :: rval(1)

  real :: a(lda, n), b(ldb, nrhs)
  real :: a_orig(lda, n), b_orig(ldb, nrhs)
  real :: adb_bv(ndir, lda, n), bdb(ndir, ldb, nrhs)
  real :: adb_ref(ndir, lda, n)
  real :: b_wrk(ldb, nrhs)
  real :: x_bar(ndir, ldb, nrhs)
  real :: adb_tmp(lda, n)

  real :: a_dir(lda, n), b_dir(ldb, nrhs)
  real :: a_plus(lda, n), a_minus(lda, n)
  real :: b_plus(ldb, nrhs), b_minus(ldb, nrhs)

  real :: vjp_ad, vjp_fd, j_plus, j_minus
  real :: abs_error, abs_reference, relative_error
  real :: err_a, err_b, max_err_ab, max_err_fd
  real :: fail_tol_fd
  logical :: suite_ok

  write (*, '(1x,a)') '========================================'
  write (*, '(1x,a)') 'Testing SGETRS_BV (vector reverse)'
  write (*, '(1x,a)') '========================================'

  strict_ok = .false.
  do strict_try = 1, strict_mat_max_try
    iseed = (/583, MOD(1271+(42 + strict_try - 1)*7, 4096), MOD(989+(42 + strict_try - 1)*13, 4096), 2*MOD(237+(42 + strict_try - 1)*19, 2048)+1/)

    do j = 1, n
      do i = 1, n
        call slarnv(1, iseed, 1, rval)
        a_orig(i, j) = (rval(1) * 2.0e0 - 1.0e0) * 0.3d0
      end do
      a_orig(j, j) = a_orig(j, j) + real(n)
    end do

    do j = 1, nrhs
      do i = 1, n
        call slarnv(1, iseed, 1, rval)
        b_orig(i, j) = rval(1) * 2.0e0 - 1.0e0
      end do
    end do

    ! Match RNG draws with test_sgetrs (ad_orig, bd_orig) before strict check.
    do j = 1, n
      do i = 1, n
        call slarnv(1, iseed, 1, rval)
      end do
    end do
    do j = 1, nrhs
      do i = 1, n
        call slarnv(1, iseed, 1, rval)
      end do
    end do

    strict_ok = lapack_strict_check_sgesv(n, a_orig, lda)
    if (strict_ok) exit
  end do
  if (.not. strict_ok) then
    write (*, *) 'FAIL: strict matrix check exhausted tries'
    stop 1
  end if

  do idir = 1, ndir
    do j = 1, nrhs
      do i = 1, n
        call slarnv(1, iseed, 1, rval)
        x_bar(idir, i, j) = rval(1) * 2.0e0 - 1.0e0
      end do
    end do
  end do

  a = a_orig
  call sgetrf(n, n, a, lda, ipiv, info)
  if (info /= 0) then
    write (*, *) 'SKIP: SGETRF info = ', info
    stop 0
  end if

  suite_ok = .true.

  do itrans = 1, 2
    if (itrans == 1) then
      trans = 'N'
      fail_tol_fd = 4.0e-3
    else
      trans = 'T'
      fail_tol_fd = 4.0e-2
    end if

    b = b_orig
    call sgetrs(trans, n, nrhs, a, lda, ipiv, b, ldb, info)
    if (info /= 0) then
      write (*, *) 'FAIL: SGETRS info = ', info, ' trans=', trans
      stop 1
    end if

    bdb = x_bar
    call sgetrs_bv(trans, n, nrhs, a, adb_bv, lda, ipiv, b, bdb, ldb, info, ndir)
    if (info /= 0) then
      write (*, *) 'FAIL: SGETRS_BV returned info = ', info, ' trans=', trans
      stop 1
    end if

    max_err_ab = 0.0d0
    do idir = 1, ndir
      b_wrk(:, :) = x_bar(idir, :, :)
      adb_tmp(:, :) = 0.0e0
      call sgetrs_b(trans, n, nrhs, a, adb_tmp, lda, ipiv, b, b_wrk, ldb, info)
      if (info /= 0) then
        write (*, *) 'FAIL: SGETRS_B ref info = ', info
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

    write (*, '(1x,a,a1,a,es12.4)') 'TRANS=', trans, ' Max |BV - scalar B|: ', max_err_ab
    if (max_err_ab > fail_tol_ab) suite_ok = .false.

    max_err_fd = 0.0d0
    do idir = 1, ndir
      do j = 1, n
        do i = 1, n
          call slarnv(1, iseed, 1, rval)
          a_dir(i, j) = rval(1) * 2.0e0 - 1.0e0
        end do
      end do
      do j = 1, nrhs
        do i = 1, n
          call slarnv(1, iseed, 1, rval)
          b_dir(i, j) = rval(1) * 2.0e0 - 1.0e0
        end do
      end do

      bdb(idir, :, :) = x_bar(idir, :, :)
      adb_tmp(:, :) = 0.0e0
      b_wrk(:, :) = bdb(idir, :, :)
      call sgetrs_b(trans, n, nrhs, a, adb_tmp, lda, ipiv, b, b_wrk, ldb, info)
      if (info /= 0) then
        write (*, *) 'SKIP: SGETRS_B for FD prep info = ', info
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
      call sgetrf(n, n, a_plus, lda, ipiv_fd, info_fd)
      if (info_fd /= 0) then
        write (*, *) 'SKIP: SGETRF (+h) info = ', info_fd
        stop 0
      end if
      call sgetrs(trans, n, nrhs, a_plus, lda, ipiv_fd, b_plus, ldb, info_fd)
      if (info_fd /= 0) then
        write (*, *) 'SKIP: SGETRS (+h) info = ', info_fd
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
      call sgetrf(n, n, a_minus, lda, ipiv_fd, info_fd)
      if (info_fd /= 0) then
        write (*, *) 'SKIP: SGETRF (-h) info = ', info_fd
        stop 0
      end if
      call sgetrs(trans, n, nrhs, a_minus, lda, ipiv_fd, b_minus, ldb, info_fd)
      if (info_fd /= 0) then
        write (*, *) 'SKIP: SGETRS (-h) info = ', info_fd
        stop 0
      end if
      j_minus = 0.0d0
      do j = 1, nrhs
        do i = 1, n
          j_minus = j_minus + b_minus(i, j) * x_bar(idir, i, j)
        end do
      end do

      vjp_fd = (j_plus - j_minus) / (2.0e0 * h)
      abs_error = abs(vjp_fd - vjp_ad)
      abs_reference = max(abs(vjp_ad), abs(vjp_fd), 1.0e-12)
      relative_error = abs_error / abs_reference
      max_err_fd = max(max_err_fd, relative_error)
    end do

    write (*, '(1x,a,a1,a,es12.4)') 'TRANS=', trans, ' Max rel err VJP vs FD: ', max_err_fd
    if (max_err_fd > fail_tol_fd) suite_ok = .false.
  end do

  if (.not. suite_ok) then
    stop 1
  end if

  write (*, '(1x,a)') 'PASS: SGETRS_BV matches SGETRS_B and FD checks.'
end program test_sgetrs_bv
