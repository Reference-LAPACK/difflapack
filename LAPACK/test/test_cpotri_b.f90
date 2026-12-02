! Scalar reverse test: VJP for CPOTRI_B vs central FD.
program test_cpotri_b
  use lapack_linear_test_helpers, only: lapack_strict_check_cpotri
  implicit none

  external :: cpotrf, cpotri, cpotri_b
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
  real :: rr(1), ri(1)
  complex :: a(lda, n), a_orig(lda, n)
  complex :: adb(lda, n), ybar(lda, n)
  complex :: a_dir(lda, n)
  complex :: a_plus(lda, n), a_minus(lda, n)
  complex :: y_plus(lda, n), y_minus(lda, n)
  complex :: wfull(lda, n), wbar(lda, n), wtmp(lda, n)
  real :: vjp_ad, vjp_fd, j_plus, j_minus
  real :: abs_error, abs_reference, relative_error
  complex :: yij

  write (*, '(1x,a)') '========================================'
  write (*, '(1x,a)') 'Testing CPOTRI_B (reverse inverse)'
  write (*, '(1x,a)') '========================================'

  strict_ok = .false.
  do strict_try = 1, strict_mat_max_try
    iseed = (/2092, MOD(1480+(42 + strict_try - 1)*7, 4096), MOD(2811+(42 + strict_try - 1)*13, 4096), 2*MOD(861+(42 + strict_try - 1)*19, 2048)+1/)

    do j = 1, n
      do i = j, n
        if (i == j) then
          call slarnv(1, iseed, 1, rr)
          a_orig(i, j) = cmplx(real(n) + rr(1), 0.0e0, 4)
        else
          call slarnv(1, iseed, 1, rr)
          call slarnv(1, iseed, 1, ri)
          a_orig(i, j) = cmplx((rr(1) * 2.0e0 - 1.0e0) * 0.3e0, (ri(1) * 2.0e0 - 1.0e0) * 0.3e0, 4)
        end if
      end do
    end do
    do j = 1, n
      do i = 1, j - 1
        a_orig(i, j) = conjg(a_orig(j, i))
      end do
    end do

    do j = 1, n
      do i = j, n
        if (i == j) then
          call slarnv(1, iseed, 1, rr)
          ybar(i, j) = cmplx(rr(1) * 2.0e0 - 1.0e0, 0.0e0, 4)
        else
          call slarnv(1, iseed, 1, rr)
          call slarnv(1, iseed, 1, ri)
          ybar(i, j) = cmplx(rr(1) * 2.0e0 - 1.0e0, ri(1) * 2.0e0 - 1.0e0, 4)
        end if
      end do
    end do
    do j = 1, n
      do i = 1, j - 1
        ybar(i, j) = conjg(ybar(j, i))
      end do
    end do
    do j = 1, n
      do i = j, n
        if (i == j) then
          call slarnv(1, iseed, 1, rr)
          a_dir(i, j) = cmplx(rr(1) * 2.0e0 - 1.0e0, 0.0e0, 4)
        else
          call slarnv(1, iseed, 1, rr)
          call slarnv(1, iseed, 1, ri)
          a_dir(i, j) = cmplx(rr(1) * 2.0e0 - 1.0e0, ri(1) * 2.0e0 - 1.0e0, 4)
        end if
      end do
    end do
    do j = 1, n
      do i = 1, j - 1
        a_dir(i, j) = conjg(a_dir(j, i))
      end do
    end do

    strict_ok = lapack_strict_check_cpotri(n, a_orig, lda)
    if (strict_ok) exit
  end do
  if (.not. strict_ok) then
    write (*, *) 'FAIL: strict matrix check (CPOTRI) exhausted tries'
    stop 1
  end if

  a = a_orig
  call cpotrf(uplo, n, a, lda, info)
  if (info /= 0) then
    write (*, *) 'SKIP: CPOTRF returned info = ', info
    stop 0
  end if
  call cpotri(uplo, n, a, lda, info)
  if (info /= 0) then
    write (*, *) 'SKIP: CPOTRI returned info = ', info
    stop 0
  end if

  adb = ybar
  call cpotri_b(uplo, n, a, adb, lda, info)
  if (info /= 0) then
    write (*, *) 'SKIP: CPOTRI_B returned info = ', info
    stop 0
  end if

  vjp_ad = 0.0e0
  do j = 1, n
    do i = 1, n
      vjp_ad = vjp_ad + real(real(conjg(adb(i, j)) * a_dir(i, j)))
    end do
  end do

  a_plus = a_orig + h * a_dir
  call cpotrf(uplo, n, a_plus, lda, info_fd)
  if (info_fd /= 0) then
    write (*, *) 'SKIP: CPOTRF (+h) failed'
    stop 0
  end if
  call cpotri(uplo, n, a_plus, lda, info_fd)
  if (info_fd /= 0) then
    write (*, *) 'SKIP: CPOTRI (+h) failed'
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
      j_plus = j_plus + real(real(conjg(yij) * ybar(i, j)))
    end do
  end do

  a_minus = a_orig - h * a_dir
  call cpotrf(uplo, n, a_minus, lda, info_fd)
  if (info_fd /= 0) then
    write (*, *) 'SKIP: CPOTRF (-h) failed'
    stop 0
  end if
  call cpotri(uplo, n, a_minus, lda, info_fd)
  if (info_fd /= 0) then
    write (*, *) 'SKIP: CPOTRI (-h) failed'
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
      j_minus = j_minus + real(real(conjg(yij) * ybar(i, j)))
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
end program test_cpotri_b

