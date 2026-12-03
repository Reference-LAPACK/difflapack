! Vector reverse test: SPOTRI_BV vs per-direction SPOTRI_B and vs FD.
program test_spotri_bv
  use lapack_linear_test_helpers, only: lapack_strict_check_spotri
  implicit none

  integer, parameter :: n = 5, lda = n, ndir = 3
  real, parameter :: h = 1.0e-3
  real, parameter :: fail_tol = 1.0e-3
  character(len=1), parameter :: uplo = 'L'

  integer, parameter :: strict_mat_max_try = 128
  integer :: strict_try
  logical :: strict_ok

  external :: spotrf, spotri, spotri_b, spotri_bv
  interface
    subroutine slarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      real, intent(out) :: x(*)
    end subroutine
  end interface

  integer :: info, info_fd, i, j, idir
  integer :: iseed(4)
  real :: rval(1)
  real :: a(lda, n), a_orig(lda, n)
  real :: adb_bv(ndir, lda, n), adb_ref(ndir, lda, n)
  real :: adb_tmp(lda, n)
  real :: ybar(ndir, lda, n)
  real :: a_dir(lda, n)
  real :: a_plus(lda, n), a_minus(lda, n)
  real :: y_plus(lda, n), y_minus(lda, n)
  real :: wbar(ndir, lda, n)
  real :: vjp_ad, vjp_fd, j_plus, j_minus
  real :: abs_error, abs_reference, relative_error
  real :: err_a, max_err_ab, max_err_fd
  real :: yij
  logical :: suite_ok

  write (*, '(1x,a)') '========================================'
  write (*, '(1x,a)') 'Testing SPOTRI_BV (vector reverse)'
  write (*, '(1x,a)') '========================================'

  strict_ok = .false.
  do strict_try = 1, strict_mat_max_try
    iseed = (/3398, MOD(1820+(42 + strict_try - 1)*7, 4096), MOD(3723+(42 + strict_try - 1)*13, 4096), 2*MOD(545+(42 + strict_try - 1)*19, 2048)+1/)

    do j = 1, n
      do i = 1, j
        call slarnv(1, iseed, 1, rval)
        a_orig(i, j) = (rval(1) * 2.0e0 - 1.0e0) * 0.3e0
      end do
    end do
    do j = 1, n
      do i = j + 1, n
        a_orig(i, j) = a_orig(j, i)
      end do
      a_orig(j, j) = a_orig(j, j) + real(n)
    end do

    do idir = 1, ndir
      do j = 1, n
        do i = 1, j
          call slarnv(1, iseed, 1, rval)
          ybar(idir, i, j) = rval(1) * 2.0e0 - 1.0e0
        end do
      end do
      do j = 1, n
        do i = j + 1, n
          ybar(idir, i, j) = ybar(idir, j, i)
        end do
      end do
    end do

    do j = 1, n
      do i = 1, n
        call slarnv(1, iseed, 1, rval)
        a_dir(i, j) = rval(1) * 2.0e0 - 1.0e0
      end do
    end do
    do j = 1, n
      do i = j + 1, n
        a_dir(i, j) = a_dir(j, i)
      end do
    end do

    strict_ok = lapack_strict_check_spotri(n, a_orig, lda)
    if (strict_ok) exit
  end do
  if (.not. strict_ok) then
    write (*, *) 'FAIL: strict matrix check (SPOTRI) exhausted tries'
    stop 1
  end if

  a = a_orig
  call spotrf(uplo, n, a, lda, info)
  if (info /= 0) then
    write (*, *) 'SKIP: SPOTRF returned info = ', info
    stop 0
  end if
  call spotri(uplo, n, a, lda, info)
  if (info /= 0) then
    write (*, *) 'SKIP: SPOTRI returned info = ', info
    stop 0
  end if

  suite_ok = .true.

  adb_bv = ybar
  call spotri_bv(uplo, n, a, adb_bv, lda, info, ndir)
  if (info /= 0) then
    write (*, *) 'SKIP: SPOTRI_BV info = ', info
    stop 0
  end if

  do idir = 1, ndir
    adb_ref(idir, :, :) = ybar(idir, :, :)
    adb_tmp(:, :) = adb_ref(idir, :, :)
    call spotri_b(uplo, n, a, adb_tmp, lda, info)
    adb_ref(idir, :, :) = adb_tmp(:, :)
    if (info /= 0) then
      write (*, *) 'SKIP: SPOTRI_B ref info = ', info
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
  if (max_err_ab > fail_tol) then
    suite_ok = .false.
    write (*, *) 'FAIL: BV vs B mismatch, max abs err = ', max_err_ab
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
    call spotrf(uplo, n, a_plus, lda, info_fd)
    if (info_fd /= 0) then
      write (*, *) 'SKIP: SPOTRF (+h) failed'
      stop 0
    end if
    call spotri(uplo, n, a_plus, lda, info_fd)
    if (info_fd /= 0) then
      write (*, *) 'SKIP: SPOTRI (+h) failed'
      stop 0
    end if
    y_plus = a_plus
    j_plus = 0.0e0
    do j = 1, n
      do i = 1, n
        if (i >= j) then
          yij = y_plus(i, j)
        else
          yij = y_plus(j, i)
        end if
        j_plus = j_plus + yij * ybar(idir, i, j)
      end do
    end do

    a_minus = a_orig - h * a_dir
    call spotrf(uplo, n, a_minus, lda, info_fd)
    if (info_fd /= 0) then
      write (*, *) 'SKIP: SPOTRF (-h) failed'
      stop 0
    end if
    call spotri(uplo, n, a_minus, lda, info_fd)
    if (info_fd /= 0) then
      write (*, *) 'SKIP: SPOTRI (-h) failed'
      stop 0
    end if
    y_minus = a_minus
    j_minus = 0.0e0
    do j = 1, n
      do i = 1, n
        if (i >= j) then
          yij = y_minus(i, j)
        else
          yij = y_minus(j, i)
        end if
        j_minus = j_minus + yij * ybar(idir, i, j)
      end do
    end do

    vjp_fd = (j_plus - j_minus) / (2.0e0 * h)
    abs_error = abs(vjp_ad - vjp_fd)
    abs_reference = max(1.0e0, abs(vjp_fd))
    relative_error = abs_error / abs_reference
    max_err_fd = max(max_err_fd, relative_error)
  end do

  if (max_err_fd > fail_tol) then
    suite_ok = .false.
    write (*, *) 'FAIL: FD mismatch, max rel err = ', max_err_fd
  end if

  if (.not. suite_ok) then
    stop 1
  end if

  write (*, '(1x,a,es12.4)') 'Max abs error (BV vs B): ', max_err_ab
  write (*, '(1x,a,es12.4)') 'Max relative error (FD VJP): ', max_err_fd
  write (*, '(1x,a)') 'All tests completed successfully.'
end program test_spotri_bv

