! Scalar reverse-mode test for SPOSV: VJP vs central FD on J = sum_ij X_ij * Xbar_ij.
program test_sposv_b
  use lapack_linear_test_helpers, only: lapack_strict_check_sposv
  implicit none

  external :: sposv, sposv_b
  interface
    subroutine slarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      real, intent(out) :: x(*)
    end subroutine
  end interface

  integer, parameter :: n = 5, nrhs = 2, lda = n, ldb = n
  real, parameter :: h = 1.0e-3

  character(len=1) :: uplo
  character(len=1) :: uplo_values(2)
  integer :: uplo_idx

  integer, parameter :: strict_mat_max_try = 128
  integer :: strict_try
  logical :: strict_ok

  integer :: info, info_fd, i, j
  integer :: iseed(4)
  real :: rval(1)

  real :: a(lda, n), b(ldb, nrhs)
  real :: a_orig(lda, n), b_orig(ldb, nrhs)
  real :: adb(lda, n), bdb(ldb, nrhs)
  real :: x_bar(ldb, nrhs)

  real :: a_dir(lda, n), b_dir(ldb, nrhs)
  real :: a_plus(lda, n), a_minus(lda, n)
  real :: b_plus(ldb, nrhs), b_minus(ldb, nrhs)

  real :: vjp_ad, vjp_fd, j_plus, j_minus
  real :: abs_error, abs_reference, relative_error
  logical :: has_large_errors

  uplo_values(1) = 'L'
  uplo_values(2) = 'U'

  do uplo_idx = 1, 2
    uplo = uplo_values(uplo_idx)

    write (*, '(1x,a)') '========================================'
    write (*, '(1x,a)') 'Testing SPOSV_B (reverse / adjoint solve)'
    write (*, '(1x,a)') '========================================'

    strict_ok = .false.
    do strict_try = 1, strict_mat_max_try
      iseed = (/1121, MOD(1839+(42 + strict_try - 1)*7, 4096), MOD(2626+(42 + strict_try - 1)*13, 4096), 2*MOD(41+(42 + strict_try - 1)*19, 2048)+1/)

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

      do j = 1, nrhs
        do i = 1, n
          call slarnv(1, iseed, 1, rval)
          b_orig(i, j) = rval(1) * 2.0e0 - 1.0e0
        end do
      end do

      do j = 1, n
        do i = 1, j
          call slarnv(1, iseed, 1, rval)
          a_dir(i, j) = rval(1) * 2.0e0 - 1.0e0
        end do
      end do
      do j = 1, n
        do i = j + 1, n
          a_dir(i, j) = a_dir(j, i)
        end do
      end do

      do j = 1, nrhs
        do i = 1, n
          call slarnv(1, iseed, 1, rval)
          b_dir(i, j) = rval(1) * 2.0e0 - 1.0e0
        end do
      end do

      do j = 1, nrhs
        do i = 1, n
          call slarnv(1, iseed, 1, rval)
          x_bar(i, j) = rval(1) * 2.0e0 - 1.0e0
        end do
      end do

      strict_ok = lapack_strict_check_sposv(n, a_orig, lda)
      if (strict_ok) exit
    end do
    if (.not. strict_ok) then
      write (*, *) 'FAIL: strict matrix check (SPOSV) exhausted tries'
      stop 1
    end if

    a = a_orig
    b = b_orig
    call sposv(uplo, n, nrhs, a, lda, b, ldb, info)
    if (info /= 0) then
      write (*, *) 'SKIP: SPOSV returned info = ', info
      stop 0
    end if

    bdb = x_bar
    call sposv_b(uplo, n, nrhs, a, adb, lda, b, bdb, ldb, info)
    if (info /= 0) then
      write (*, *) 'SKIP: SPOSV_B returned info = ', info
      stop 0
    end if

    vjp_ad = 0.0e0
    do j = 1, n
      do i = 1, n
        vjp_ad = vjp_ad + adb(i, j) * a_dir(i, j)
      end do
    end do
    do j = 1, nrhs
      do i = 1, n
        vjp_ad = vjp_ad + bdb(i, j) * b_dir(i, j)
      end do
    end do

    a_plus = a_orig + h * a_dir
    b_plus = b_orig + h * b_dir
    call sposv(uplo, n, nrhs, a_plus, lda, b_plus, ldb, info_fd)
    if (info_fd /= 0) then
      write (*, *) 'SKIP: SPOSV (+h) info = ', info_fd
      stop 0
    end if
    j_plus = 0.0e0
    do j = 1, nrhs
      do i = 1, n
        j_plus = j_plus + b_plus(i, j) * x_bar(i, j)
      end do
    end do

    a_minus = a_orig - h * a_dir
    b_minus = b_orig - h * b_dir
    call sposv(uplo, n, nrhs, a_minus, lda, b_minus, ldb, info_fd)
    if (info_fd /= 0) then
      write (*, *) 'SKIP: SPOSV (-h) info = ', info_fd
      stop 0
    end if
    j_minus = 0.0e0
    do j = 1, nrhs
      do i = 1, n
        j_minus = j_minus + b_minus(i, j) * x_bar(i, j)
      end do
    end do

    vjp_fd = (j_plus - j_minus) / (2.0e0 * h)

    abs_error = abs(vjp_fd - vjp_ad)
    abs_reference = max(abs(vjp_ad), abs(vjp_fd), 1.0e-6)
    relative_error = abs_error / abs_reference
    has_large_errors = (relative_error > 5.0e-3) .or. (relative_error /= relative_error)

    write (*, '(1x,a,es12.4)') 'Relative error (VJP vs FD): ', relative_error
    if (has_large_errors) then
      write (*, *) 'FAIL: VJP mismatch vs finite differences'
      stop 1
    end if

    write (*, '(1x,a)') 'PASS: Adjoint matches finite differences.'
  end do  ! uplo loop

end program test_sposv_b
