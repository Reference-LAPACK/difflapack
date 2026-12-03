! Reverse test: J = sum_ij Ybar_ij * inv(A)_ij; SGETRI_B vs FD.
program test_sgetri_b
  use lapack_linear_test_helpers, only: lapack_strict_check_sgetri
  implicit none

  integer, parameter :: n = 5, lda = n
  integer, parameter :: lwork = max(10 * n, n * n)
  real, parameter :: h = 1.0e-3

  integer, parameter :: strict_mat_max_try = 128
  integer :: strict_try
  logical :: strict_ok

  external :: sgetrf, sgetri, sgetri_b
  interface
    subroutine slarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      real, intent(out) :: x(*)
    end subroutine
  end interface

  integer :: info, info_fd, i, j
  integer :: ipiv(n), ipiv_fd(n), iseed(4)
  real :: rval(1)
  real :: a(lda, n), a_orig(lda, n)
  real :: adb(lda, n), y_bar(lda, n)
  real :: a_dir(lda, n)
  real :: a_plus(lda, n), a_minus(lda, n)
  real :: work(lwork)
  real :: vjp_ad, vjp_fd, j_plus, j_minus
  real :: abs_error, abs_reference, relative_error
  logical :: has_large_errors

  write (*, '(1x,a)') '========================================'
  write (*, '(1x,a)') 'Testing SGETRI_B (reverse inverse)'
  write (*, '(1x,a)') '========================================'

  strict_ok = .false.
  do strict_try = 1, strict_mat_max_try
    iseed = (/841, MOD(2432+(42 + strict_try - 1)*7, 4096), MOD(1689+(42 + strict_try - 1)*13, 4096), 2*MOD(238+(42 + strict_try - 1)*19, 2048)+1/)

    do j = 1, n
      do i = 1, n
        call slarnv(1, iseed, 1, rval)
        a_orig(i, j) = (rval(1) * 2.0e0 - 1.0e0) * 0.3e0
      end do
      a_orig(j, j) = a_orig(j, j) + real(n)
    end do

    do j = 1, n
      do i = 1, n
        call slarnv(1, iseed, 1, rval)
        a_dir(i, j) = rval(1) * 2.0e0 - 1.0e0
        call slarnv(1, iseed, 1, rval)
        y_bar(i, j) = rval(1) * 2.0e0 - 1.0e0
      end do
    end do

    strict_ok = lapack_strict_check_sgetri(n, a_orig, lda)
    if (strict_ok) exit
  end do
  if (.not. strict_ok) then
    write (*, *) 'FAIL: strict matrix check (SGETRI) exhausted tries'
    stop 1
  end if

  a = a_orig
  call sgetrf(n, n, a, lda, ipiv, info)
  if (info /= 0) then
    write (*, *) 'SKIP: SGETRF info = ', info
    stop 0
  end if
  call sgetri(n, a, lda, ipiv, work, lwork, info)
  if (info /= 0) then
    write (*, *) 'SKIP: SGETRI info = ', info
    stop 0
  end if

  adb = y_bar
  call sgetri_b(n, a, adb, lda, info)
  if (info /= 0) then
    write (*, *) 'SKIP: SGETRI_B info = ', info
    stop 0
  end if

  vjp_ad = sum(adb * a_dir)

  a_plus = a_orig + h * a_dir
  call sgetrf(n, n, a_plus, lda, ipiv_fd, info_fd)
  if (info_fd /= 0) then
    write (*, *) 'SKIP: SGETRF (+h)'
    stop 0
  end if
  call sgetri(n, a_plus, lda, ipiv_fd, work, lwork, info_fd)
  if (info_fd /= 0) then
    write (*, *) 'SKIP: SGETRI (+h)'
    stop 0
  end if
  j_plus = sum(a_plus * y_bar)

  a_minus = a_orig - h * a_dir
  call sgetrf(n, n, a_minus, lda, ipiv_fd, info_fd)
  if (info_fd /= 0) then
    write (*, *) 'SKIP: SGETRF (-h)'
    stop 0
  end if
  call sgetri(n, a_minus, lda, ipiv_fd, work, lwork, info_fd)
  if (info_fd /= 0) then
    write (*, *) 'SKIP: SGETRI (-h)'
    stop 0
  end if
  j_minus = sum(a_minus * y_bar)

  vjp_fd = (j_plus - j_minus) / (2.0e0 * h)

  abs_error = abs(vjp_fd - vjp_ad)
  abs_reference = max(abs(vjp_ad), abs(vjp_fd), 1.0e-12)
  relative_error = abs_error / abs_reference
  has_large_errors = relative_error > 5.0e-2

  write (*, '(1x,a,es12.4)') 'Relative error (VJP vs FD): ', relative_error
  if (has_large_errors) then
    write (*, *) 'FAIL: VJP mismatch vs finite differences'
    stop 1
  end if

  write (*, '(1x,a)') 'PASS: Adjoint matches finite differences.'
end program test_sgetri_b
