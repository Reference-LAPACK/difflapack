! Reverse test: J = sum_ij Ybar_ij * inv(A)_ij; DGETRI_B vs FD.
program test_dgetri_b
  use lapack_linear_test_helpers, only: lapack_strict_check_dgetri
  implicit none

  integer, parameter :: n = 5, lda = n
  integer, parameter :: lwork = max(10 * n, n * n)
  double precision, parameter :: h = 1.0d-6

  integer, parameter :: strict_mat_max_try = 128
  integer :: strict_try
  logical :: strict_ok

  external :: dgetrf, dgetri, dgetri_b, dgetrf_b
  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
    end subroutine
  end interface

  integer :: info, info_fd, i, j
  integer :: ipiv(n), ipiv_fd(n), iseed(4)
  double precision :: rval(1)
  double precision :: a(lda, n), a_orig(lda, n)
  double precision :: a_fac(lda, n)
  double precision :: adb(lda, n), y_bar(lda, n)
  double precision :: work_getrf(lda, n, 4)
  double precision :: a_dir(lda, n)
  double precision :: a_plus(lda, n), a_minus(lda, n)
  double precision :: work(lwork)
  double precision :: vjp_ad, vjp_fd, j_plus, j_minus
  double precision :: abs_error, abs_reference, relative_error
  logical :: has_large_errors

  write (*, '(1x,a)') '========================================'
  write (*, '(1x,a)') 'Testing DGETRI_B (reverse inverse)'
  write (*, '(1x,a)') '========================================'

  strict_ok = .false.
  do strict_try = 1, strict_mat_max_try
    iseed = (/2613, MOD(2263+(42 + strict_try - 1)*7, 4096), MOD(1940+(42 + strict_try - 1)*13, 4096), 2*MOD(638+(42 + strict_try - 1)*19, 2048)+1/)

    do j = 1, n
      do i = 1, n
        call dlarnv(1, iseed, 1, rval)
        a_orig(i, j) = (rval(1) * 2.0d0 - 1.0d0) * 0.3d0
      end do
      a_orig(j, j) = a_orig(j, j) + dble(n)
    end do

    do j = 1, n
      do i = 1, n
        call dlarnv(1, iseed, 1, rval)
        a_dir(i, j) = rval(1) * 2.0d0 - 1.0d0
        call dlarnv(1, iseed, 1, rval)
        y_bar(i, j) = rval(1) * 2.0d0 - 1.0d0
      end do
    end do

    strict_ok = lapack_strict_check_dgetri(n, a_orig, lda)
    if (strict_ok) exit
  end do
  if (.not. strict_ok) then
    write (*, *) 'FAIL: strict matrix check (DGETRI) exhausted tries'
    stop 1
  end if

  a = a_orig
  call dgetrf(n, n, a, lda, ipiv, info)
  if (info /= 0) then
    write (*, *) 'SKIP: DGETRF info = ', info
    stop 0
  end if
  a_fac = a

  adb = y_bar
  call dgetri_b(n, a_fac, adb, lda, ipiv, work, lwork, info)
  if (info /= 0) then
    write (*, *) 'SKIP: DGETRI_B info = ', info
    stop 0
  end if

  call dgetrf_b(n, n, a, adb, lda, ipiv, info, work_getrf)
  if (info /= 0) then
    write (*, *) 'SKIP: DGETRF_B info = ', info
    stop 0
  end if

  vjp_ad = sum(adb * a_dir)

  a_plus = a_orig + h * a_dir
  call dgetrf(n, n, a_plus, lda, ipiv_fd, info_fd)
  if (info_fd /= 0) then
    write (*, *) 'SKIP: DGETRF (+h)'
    stop 0
  end if
  call dgetri(n, a_plus, lda, ipiv_fd, work, lwork, info_fd)
  if (info_fd /= 0) then
    write (*, *) 'SKIP: DGETRI (+h)'
    stop 0
  end if
  j_plus = sum(a_plus * y_bar)

  a_minus = a_orig - h * a_dir
  call dgetrf(n, n, a_minus, lda, ipiv_fd, info_fd)
  if (info_fd /= 0) then
    write (*, *) 'SKIP: DGETRF (-h)'
    stop 0
  end if
  call dgetri(n, a_minus, lda, ipiv_fd, work, lwork, info_fd)
  if (info_fd /= 0) then
    write (*, *) 'SKIP: DGETRI (-h)'
    stop 0
  end if
  j_minus = sum(a_minus * y_bar)

  vjp_fd = (j_plus - j_minus) / (2.0d0 * h)

  abs_error = abs(vjp_fd - vjp_ad)
  abs_reference = max(abs(vjp_ad), abs(vjp_fd), 1.0d-12)
  relative_error = abs_error / abs_reference
  has_large_errors = relative_error > 1.0d-3

  write (*, '(1x,a,es12.4)') 'Relative error (VJP vs FD): ', relative_error
  if (has_large_errors) then
    write (*, *) 'FAIL: VJP mismatch vs finite differences'
    stop 1
  end if

  write (*, '(1x,a)') 'PASS: Adjoint matches finite differences.'
end program test_dgetri_b
