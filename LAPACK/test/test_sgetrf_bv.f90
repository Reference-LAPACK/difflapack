! Vector reverse test: SGETRF_BV vs per-direction SGETRF_B and vs FD.
program test_sgetrf_bv
  use lapack_linear_test_helpers, only: lapack_strict_check_sgetrf
  implicit none

  integer, parameter :: n = 5, lda = n, ndir = 3
  real, parameter :: h = 1.0e-3
  real, parameter :: fail_tol = 1.0e-3

  integer, parameter :: strict_mat_max_try = 128
  integer :: strict_try
  logical :: strict_ok

  external :: sgetrf, sgetrf_b, sgetrf_bv
  interface
    subroutine slarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      real, intent(out) :: x(*)
    end subroutine
  end interface

  integer :: info, info_fd, i, j, idir
  integer :: ipiv(n), ipiv_fd(n), iseed(4)
  real :: rval(1)
  real :: a(lda, n), a_orig(lda, n)
  real :: adb_bv(ndir, lda, n), adb_ref(ndir, lda, n)
  real :: adb_tmp(lda, n)
  real :: lu_bar(ndir, lda, n)
  real :: a_dir(lda, n)
  real :: a_plus(lda, n), a_minus(lda, n)
  real :: lu_plus(lda, n), lu_minus(lda, n)
  real :: work(lda, n, 4, ndir)
  real :: vjp_ad, vjp_fd, j_plus, j_minus
  real :: abs_error, abs_reference, relative_error
  real :: err_a, max_err_ab, max_err_fd
  logical :: suite_ok

  write (*, '(1x,a)') '========================================'
  write (*, '(1x,a)') 'Testing SGETRF_BV (vector reverse)'
  write (*, '(1x,a)') '========================================'

  strict_ok = .false.
  do strict_try = 1, strict_mat_max_try
    iseed = (/2990, MOD(2856+(42 + strict_try - 1)*7, 4096), MOD(1912+(42 + strict_try - 1)*13, 4096), 2*MOD(1434+(42 + strict_try - 1)*19, 2048)+1/)

    do j = 1, n
      do i = 1, n
        call slarnv(1, iseed, 1, rval)
        a_orig(i, j) = (rval(1) * 2.0e0 - 1.0e0) * 0.3e0
      end do
      a_orig(j, j) = a_orig(j, j) + real(n)
    end do

    do idir = 1, ndir
      do j = 1, n
        do i = 1, n
          call slarnv(1, iseed, 1, rval)
          lu_bar(idir, i, j) = rval(1) * 2.0e0 - 1.0e0
        end do
      end do
    end do

    do j = 1, n
      do i = 1, n
        call slarnv(1, iseed, 1, rval)
        a_dir(i, j) = rval(1) * 2.0e0 - 1.0e0
      end do
    end do

    strict_ok = lapack_strict_check_sgetrf(n, a_orig, lda)
    if (strict_ok) exit
  end do
  if (.not. strict_ok) then
    write (*, *) 'FAIL: strict matrix check (SGETRF) exhausted tries'
    stop 1
  end if

  a = a_orig
  call sgetrf(n, n, a, lda, ipiv, info)
  if (info /= 0) then
    write (*, *) 'SKIP: SGETRF returned info = ', info
    stop 0
  end if

  suite_ok = .true.

  adb_bv = lu_bar
  call sgetrf_bv(n, n, a, adb_bv, lda, ipiv, info, ndir, work)
  if (info /= 0) then
    write (*, *) 'SKIP: SGETRF_BV info = ', info
    stop 0
  end if

  do idir = 1, ndir
    adb_ref(idir, :, :) = lu_bar(idir, :, :)
    adb_tmp(:, :) = adb_ref(idir, :, :)
    call sgetrf_b(n, n, a, adb_tmp, lda, ipiv, info, work(1, 1, 1, 1))
    adb_ref(idir, :, :) = adb_tmp(:, :)
    if (info /= 0) then
      write (*, *) 'SKIP: SGETRF_B ref info = ', info
      stop 0
    end if
  end do

  max_err_ab = 0.0e0
  do idir = 1, ndir
    do j = 1, n
      do i = 1, n
        err_a = abs(adb_bv(idir, i, j) - adb_ref(idir, i, j))
        max_err_ab = max(max_err_ab, err_a)
      end do
    end do
  end do
  if (max_err_ab > 1.0e-5) then
    write (*, *) 'FAIL: BV vs B mismatch, max_err = ', max_err_ab
    stop 1
  end if

  max_err_fd = 0.0e0
  do idir = 1, ndir
    vjp_ad = 0.0e0
    do j = 1, n
      do i = 1, n
        vjp_ad = vjp_ad + adb_bv(idir, i, j) * a_dir(i, j)
      end do
    end do

    a_plus = a_orig + h * a_dir
    call sgetrf(n, n, a_plus, lda, ipiv_fd, info_fd)
    if (info_fd /= 0) then
      write (*, *) 'SKIP: SGETRF (+h)'
      stop 0
    end if
    lu_plus = a_plus
    j_plus = sum(lu_plus * lu_bar(idir, :, :))

    a_minus = a_orig - h * a_dir
    call sgetrf(n, n, a_minus, lda, ipiv_fd, info_fd)
    if (info_fd /= 0) then
      write (*, *) 'SKIP: SGETRF (-h)'
      stop 0
    end if
    lu_minus = a_minus
    j_minus = sum(lu_minus * lu_bar(idir, :, :))

    vjp_fd = (j_plus - j_minus) / (2.0e0 * h)
    abs_error = abs(vjp_fd - vjp_ad)
    abs_reference = max(abs(vjp_ad), abs(vjp_fd), 1.0e-12)
    relative_error = abs_error / abs_reference
    max_err_fd = max(max_err_fd, relative_error)
    if (relative_error > fail_tol) suite_ok = .false.
  end do

  write (*, '(1x,a,es12.4)') 'Max rel error BV vs FD (per dir): ', max_err_fd
  if (.not. suite_ok) then
    write (*, *) 'FAIL: BV vs FD'
    stop 1
  end if
  write (*, '(1x,a)') 'PASS.'
end program test_sgetrf_bv
