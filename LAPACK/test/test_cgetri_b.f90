! Reverse test: J = sum_ij Ybar_ij * inv(A)_ij; CGETRI_B vs FD.
program test_cgetri_b
  use lapack_linear_test_helpers, only: lapack_strict_check_cgetri
  implicit none

  integer, parameter :: n = 5, lda = n
  integer, parameter :: lwork = max(10 * n, n * n)
  real, parameter :: h = 1.0e-3

  integer, parameter :: strict_mat_max_try = 128
  integer :: strict_try
  logical :: strict_ok

  external :: cgetrf, cgetri, cgetri_b
  interface
    subroutine slarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      real, intent(out) :: x(*)
    end subroutine
  end interface

  integer :: info, info_fd, i, j
  integer :: ipiv(n), ipiv_fd(n), iseed(4)
  real :: rr(1), ri(1)
  complex :: a(lda, n), a_orig(lda, n)
  complex :: adb(lda, n), y_bar(lda, n)
  complex :: a_dir(lda, n)
  complex :: a_plus(lda, n), a_minus(lda, n)
  complex :: work(lwork)
  real :: vjp_ad, vjp_fd, j_plus, j_minus
  real :: abs_error, abs_reference, relative_error
  logical :: has_large_errors

  write (*, '(1x,a)') '========================================'
  write (*, '(1x,a)') 'Testing CGETRI_B (reverse inverse)'
  write (*, '(1x,a)') '========================================'

  strict_ok = .false.
  do strict_try = 1, strict_mat_max_try
    iseed = (/3684, MOD(595+(42 + strict_try - 1)*7, 4096), MOD(2126+(42 + strict_try - 1)*13, 4096), 2*MOD(1731+(42 + strict_try - 1)*19, 2048)+1/)

    do j = 1, n
      do i = 1, n
        call slarnv(1, iseed, 1, rr)
        call slarnv(1, iseed, 1, ri)
        a_orig(i, j) = cmplx((rr(1) * 2.0e0 - 1.0e0) * 0.3e0, (ri(1) * 2.0e0 - 1.0e0) * 0.3e0, 4)
      end do
      a_orig(j, j) = a_orig(j, j) + cmplx(real(n), 0.0e0, 4)
    end do

    do j = 1, n
      do i = 1, n
        call slarnv(1, iseed, 1, rr)
        call slarnv(1, iseed, 1, ri)
        a_dir(i, j) = cmplx(rr(1) * 2.0e0 - 1.0e0, ri(1) * 2.0e0 - 1.0e0, 4)
        call slarnv(1, iseed, 1, rr)
        call slarnv(1, iseed, 1, ri)
        y_bar(i, j) = cmplx(rr(1) * 2.0e0 - 1.0e0, ri(1) * 2.0e0 - 1.0e0, 4)
      end do
    end do

    strict_ok = lapack_strict_check_cgetri(n, a_orig, lda)
    if (strict_ok) exit
  end do
  if (.not. strict_ok) then
    write (*, *) 'FAIL: strict matrix check (CGETRI) exhausted tries'
    stop 1
  end if

  a = a_orig
  call cgetrf(n, n, a, lda, ipiv, info)
  if (info /= 0) then
    write (*, *) 'SKIP: CGETRF info = ', info
    stop 0
  end if
  call cgetri(n, a, lda, ipiv, work, lwork, info)
  if (info /= 0) then
    write (*, *) 'SKIP: CGETRI info = ', info
    stop 0
  end if

  adb = y_bar
  call cgetri_b(n, a, adb, lda, info)
  if (info /= 0) then
    write (*, *) 'SKIP: CGETRI_B info = ', info
    stop 0
  end if

  vjp_ad = sum(real(real(conjg(adb) * a_dir)))

  a_plus = a_orig + h * a_dir
  call cgetrf(n, n, a_plus, lda, ipiv_fd, info_fd)
  if (info_fd /= 0) then
    write (*, *) 'SKIP: CGETRF (+h)'
    stop 0
  end if
  call cgetri(n, a_plus, lda, ipiv_fd, work, lwork, info_fd)
  if (info_fd /= 0) then
    write (*, *) 'SKIP: CGETRI (+h)'
    stop 0
  end if
  j_plus = sum(real(real(conjg(a_plus) * y_bar)))

  a_minus = a_orig - h * a_dir
  call cgetrf(n, n, a_minus, lda, ipiv_fd, info_fd)
  if (info_fd /= 0) then
    write (*, *) 'SKIP: CGETRF (-h)'
    stop 0
  end if
  call cgetri(n, a_minus, lda, ipiv_fd, work, lwork, info_fd)
  if (info_fd /= 0) then
    write (*, *) 'SKIP: CGETRI (-h)'
    stop 0
  end if
  j_minus = sum(real(real(conjg(a_minus) * y_bar)))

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
end program test_cgetri_b
