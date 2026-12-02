! Scalar reverse test: VJP for SPOTRF_B vs central FD.
program test_spotrf_b
  use lapack_linear_test_helpers, only: lapack_strict_check_spotrf
  implicit none

  external :: spotrf, spotrf_b
  interface
    subroutine slarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      real, intent(out) :: x(*)
    end subroutine
  end interface

  integer, parameter :: n = 5, lda = n
  real, parameter :: h = 1.0e-3
  character(len=1) :: uplo
  integer :: iup

  integer, parameter :: strict_mat_max_try = 128
  integer :: strict_try
  logical :: strict_ok

  integer :: info, info_fd, i, j
  integer :: iseed(4)
  real :: rval(1)
  real :: a(lda, n), a_orig(lda, n)
  real :: adb(lda, n), lbar(lda, n)
  real :: a_dir(lda, n)
  real :: a_plus(lda, n), a_minus(lda, n)
  real :: l_plus(lda, n), l_minus(lda, n)
  real :: work(lda, n, 3)
  real :: vjp_ad, vjp_fd, j_plus, j_minus
  real :: abs_error, abs_reference, relative_error

  write (*, '(1x,a)') '========================================'
  write (*, '(1x,a)') 'Testing SPOTRF_B (reverse Cholesky)'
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
      iseed = (/2393, MOD(681+(42 + strict_try - 1)*7, 4096), MOD(198+(42 + strict_try - 1)*13, 4096), 2*MOD(1171+(42 + strict_try - 1)*19, 2048)+1/)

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
      do i = 1, n
        call slarnv(1, iseed, 1, rval)
        a_dir(i, j) = rval(1) * 2.0e0 - 1.0e0
        call slarnv(1, iseed, 1, rval)
        lbar(i, j) = 0.0e0
      end do
    end do
    do j = 1, n
      do i = j + 1, n
        a_dir(i, j) = a_dir(j, i)
      end do
    end do
    if (uplo == 'L' .or. uplo == 'l') then
      do j = 1, n
        do i = j, n
          call slarnv(1, iseed, 1, rval)
          lbar(i, j) = rval(1) * 2.0e0 - 1.0e0
        end do
      end do
    else
      do j = 1, n
        do i = 1, j
          call slarnv(1, iseed, 1, rval)
          lbar(i, j) = rval(1) * 2.0e0 - 1.0e0
        end do
      end do
    end if

      strict_ok = lapack_strict_check_spotrf(n, a_orig, lda)
      if (strict_ok) exit
    end do
    if (.not. strict_ok) then
      write (*, *) 'FAIL: strict matrix check (SPOTRF) exhausted tries, UPLO =', uplo
      stop 1
    end if

    a = a_orig
    call spotrf(uplo, n, a, lda, info)
    if (info /= 0) then
      write (*, *) 'SKIP: SPOTRF returned info = ', info
      stop 0
    end if

    adb = lbar
    call spotrf_b(uplo, n, a, adb, lda, info, work)
    if (info /= 0) then
      write (*, *) 'SKIP: SPOTRF_B returned info = ', info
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
    l_plus = a_plus
    j_plus = 0.0e0
    if (uplo == 'L' .or. uplo == 'l') then
      do j = 1, n
        do i = j, n
          j_plus = j_plus + l_plus(i, j) * lbar(i, j)
        end do
      end do
    else
      do j = 1, n
        do i = 1, j
          j_plus = j_plus + l_plus(i, j) * lbar(i, j)
        end do
      end do
    end if

    a_minus = a_orig - h * a_dir
    call spotrf(uplo, n, a_minus, lda, info_fd)
    if (info_fd /= 0) then
      write (*, *) 'SKIP: SPOTRF (-h) failed'
      stop 0
    end if
    l_minus = a_minus
    j_minus = 0.0e0
    if (uplo == 'L' .or. uplo == 'l') then
      do j = 1, n
        do i = j, n
          j_minus = j_minus + l_minus(i, j) * lbar(i, j)
        end do
      end do
    else
      do j = 1, n
        do i = 1, j
          j_minus = j_minus + l_minus(i, j) * lbar(i, j)
        end do
      end do
    end if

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
  end do
  write (*, '(1x,a)') 'All tests completed successfully.'
end program test_spotrf_b

