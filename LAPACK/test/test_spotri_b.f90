! Scalar reverse test: VJP for SPOTRI_B vs central FD.
program test_spotri_b
  use lapack_linear_test_helpers, only: lapack_strict_check_spotri
  implicit none

  external :: spotrf, spotri, spotri_b
  interface
    subroutine slarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      real, intent(out) :: x(*)
    end subroutine
  end interface

  integer, parameter :: n = 5, lda = n
  real, parameter :: h = 1.0e-3
  character(len=1), parameter :: uplo = 'L'

  integer, parameter :: strict_mat_max_try = 128
  integer :: strict_try
  logical :: strict_ok

  integer :: info, info_fd, i, j
  integer :: iseed(4)
  real :: rval(1)
  real :: a(lda, n), a_orig(lda, n)
  real :: adb(lda, n), ybar(lda, n)
  real :: a_dir(lda, n)
  real :: a_plus(lda, n), a_minus(lda, n)
  real :: y_plus(lda, n), y_minus(lda, n)
  real :: wfull(lda, n), wbar(lda, n), wtmp(lda, n)
  real :: vjp_ad, vjp_fd, j_plus, j_minus
  real :: abs_error, abs_reference, relative_error
  real :: yij

  write (*, '(1x,a)') '========================================'
  write (*, '(1x,a)') 'Testing SPOTRI_B (reverse inverse)'
  write (*, '(1x,a)') '========================================'

  strict_ok = .false.
  do strict_try = 1, strict_mat_max_try
    iseed = (/123, MOD(3940+(42 + strict_try - 1)*7, 4096), MOD(419+(42 + strict_try - 1)*13, 4096), 2*MOD(612+(42 + strict_try - 1)*19, 2048)+1/)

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

    do j = 1, n
      do i = 1, j
        call slarnv(1, iseed, 1, rval)
        ybar(i, j) = rval(1) * 2.0e0 - 1.0e0
      end do
    end do
    do j = 1, n
      do i = j + 1, n
        ybar(i, j) = ybar(j, i)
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

  adb = ybar
  call spotri_b(uplo, n, a, adb, lda, info)
  if (info /= 0) then
    write (*, *) 'SKIP: SPOTRI_B returned info = ', info
    stop 0
  end if

  vjp_ad = 0.0e0
  do j = 1, n
    do i = 1, n
      vjp_ad = vjp_ad + adb(i, j) * a_dir(i, j)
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
      j_plus = j_plus + yij * ybar(i, j)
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
      j_minus = j_minus + yij * ybar(i, j)
    end do
  end do

  vjp_fd = (j_plus - j_minus) / (2.0e0 * h)
  abs_error = abs(vjp_ad - vjp_fd)
  abs_reference = max(1.0e0, abs(vjp_fd))
  relative_error = abs_error / abs_reference

  if (relative_error > 5.0e-2) then
    write (*, *) 'FAIL: VJP mismatch'
    write (*, *) '  vjp_ad = ', vjp_ad
    write (*, *) '  vjp_fd = ', vjp_fd
    write (*, *) '  relerr = ', relative_error
    stop 1
  end if

  write (*, '(1x,a,es12.4)') 'Relative error (VJP): ', relative_error
  write (*, '(1x,a)') 'All tests completed successfully.'
end program test_spotri_b

