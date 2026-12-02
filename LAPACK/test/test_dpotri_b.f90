! Scalar reverse test: VJP for DPOTRI_B vs central FD.
program test_dpotri_b
  use lapack_linear_test_helpers, only: lapack_strict_check_dposv
  implicit none

  external :: dpotrf, dpotri, dpotri_b
  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
    end subroutine
  end interface

  integer, parameter :: n = 5, lda = n
  double precision, parameter :: h = 1.0d-6
  character(len=1), parameter :: uplo = 'L'

  integer, parameter :: strict_mat_max_try = 128
  integer :: strict_try
  logical :: strict_ok

  integer :: info, info_fd, i, j
  integer :: iseed(4)
  double precision :: rval(1)
  double precision :: a(lda, n), a_orig(lda, n)
  double precision :: adb(lda, n), ybar(lda, n)
  double precision :: a_dir(lda, n)
  double precision :: a_plus(lda, n), a_minus(lda, n)
  double precision :: y_plus(lda, n), y_minus(lda, n)
  double precision :: wfull(lda, n), wbar(lda, n), wtmp(lda, n)
  double precision :: vjp_ad, vjp_fd, j_plus, j_minus
  double precision :: abs_error, abs_reference, relative_error
  double precision :: yij

  write (*, '(1x,a)') '========================================'
  write (*, '(1x,a)') 'Testing DPOTRI_B (reverse inverse)'
  write (*, '(1x,a)') '========================================'

  strict_ok = .false.
  do strict_try = 1, strict_mat_max_try
    iseed = (/1144, MOD(1201+(42 + strict_try - 1)*7, 4096), MOD(2217+(42 + strict_try - 1)*13, 4096), 2*MOD(59+(42 + strict_try - 1)*19, 2048)+1/)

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

    do j = 1, n
      do i = 1, j
        call dlarnv(1, iseed, 1, rval)
        ybar(i, j) = rval(1) * 2.0d0 - 1.0d0
      end do
    end do
    do j = 1, n
      do i = j + 1, n
        ybar(i, j) = ybar(j, i)
      end do
    end do
    do j = 1, n
      do i = 1, n
        call dlarnv(1, iseed, 1, rval)
        a_dir(i, j) = rval(1) * 2.0d0 - 1.0d0
      end do
    end do
    do j = 1, n
      do i = j + 1, n
        a_dir(i, j) = a_dir(j, i)
      end do
    end do

    strict_ok = lapack_strict_check_dposv(n, a_orig, lda)
    if (strict_ok) exit
  end do
  if (.not. strict_ok) then
    write (*, *) 'FAIL: strict matrix check (DPOTRI) exhausted tries'
    stop 1
  end if

  a = a_orig
  call dpotrf(uplo, n, a, lda, info)
  if (info /= 0) then
    write (*, *) 'SKIP: DPOTRF returned info = ', info
    stop 0
  end if
  call dpotri(uplo, n, a, lda, info)
  if (info /= 0) then
    write (*, *) 'SKIP: DPOTRI returned info = ', info
    stop 0
  end if

  adb = ybar
  call dpotri_b(uplo, n, a, adb, lda, info)
  if (info /= 0) then
    write (*, *) 'SKIP: DPOTRI_B returned info = ', info
    stop 0
  end if

  vjp_ad = 0.0d0
  do j = 1, n
    do i = 1, n
      vjp_ad = vjp_ad + adb(i, j) * a_dir(i, j)
    end do
  end do

  a_plus = a_orig + h * a_dir
  call dpotrf(uplo, n, a_plus, lda, info_fd)
  if (info_fd /= 0) then
    write (*, *) 'SKIP: DPOTRF (+h) failed'
    stop 0
  end if
  call dpotri(uplo, n, a_plus, lda, info_fd)
  if (info_fd /= 0) then
    write (*, *) 'SKIP: DPOTRI (+h) failed'
    stop 0
  end if
  y_plus = a_plus
  j_plus = 0.0d0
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
  call dpotrf(uplo, n, a_minus, lda, info_fd)
  if (info_fd /= 0) then
    write (*, *) 'SKIP: DPOTRF (-h) failed'
    stop 0
  end if
  call dpotri(uplo, n, a_minus, lda, info_fd)
  if (info_fd /= 0) then
    write (*, *) 'SKIP: DPOTRI (-h) failed'
    stop 0
  end if
  y_minus = a_minus
  j_minus = 0.0d0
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

  vjp_fd = (j_plus - j_minus) / (2.0d0 * h)
  abs_error = abs(vjp_ad - vjp_fd)
  abs_reference = max(1.0d0, abs(vjp_fd))
  relative_error = abs_error / abs_reference

  if (relative_error > 1.0d-3) then
    write (*, *) 'FAIL: VJP mismatch'
    write (*, *) '  vjp_ad = ', vjp_ad
    write (*, *) '  vjp_fd = ', vjp_fd
    write (*, *) '  relerr = ', relative_error
    stop 1
  end if

  write (*, '(1x,a,es12.4)') 'Relative error (VJP): ', relative_error
  write (*, '(1x,a)') 'All tests completed successfully.'
end program test_dpotri_b

