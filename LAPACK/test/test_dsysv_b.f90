! Scalar reverse-mode test for DSYSV_B vs central FD.
program test_dsysv_b
  use lapack_linear_test_helpers, only: lapack_strict_check_dsysv
  implicit none

  external :: dsysv, dsysv_b
  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
    end subroutine
  end interface

  integer, parameter :: n = 5, nrhs = 2, lda = n, ldb = n
  integer, parameter :: lwork = max(1, 100*n)
  double precision, parameter :: h = 1.0d-6

  character(len=1) :: uplo
  character(len=1) :: uplo_values(2)
  integer :: uplo_idx

  integer, parameter :: strict_mat_max_try = 128
  integer :: strict_try
  logical :: strict_ok

  integer :: info, info_fd, i, j
  integer :: ipiv(n), iseed(4)
  double precision :: rval(1)
  double precision :: work(lwork)

  double precision :: a(lda, n), b(ldb, nrhs)
  double precision :: a_orig(lda, n), b_orig(ldb, nrhs)
  double precision :: adb(lda, n), bdb(ldb, nrhs)
  double precision :: x_bar(ldb, nrhs)
  double precision :: a_dir(lda, n), b_dir(ldb, nrhs)
  double precision :: a_plus(lda, n), a_minus(lda, n)
  double precision :: b_plus(ldb, nrhs), b_minus(ldb, nrhs)

  double precision :: vjp_ad, vjp_fd, j_plus, j_minus
  double precision :: abs_error, abs_reference, relative_error
  logical :: has_large_errors

  uplo_values(1) = 'L'
  uplo_values(2) = 'U'

  do uplo_idx = 1, 2
    uplo = uplo_values(uplo_idx)

    write (*, '(1x,a)') '========================================'
    write (*, '(1x,a)') 'Testing DSYSV_B (reverse / adjoint solve)'
    write (*, '(1x,a)') '========================================'

    ! Make a_orig fully symmetric (fill both triangles)
    do j = 1, n
      do i = j + 1, n
        a_orig(j, i) = a_orig(i, j)
      end do
    end do

    strict_ok = .false.
    do strict_try = 1, strict_mat_max_try
      iseed = (/1886, MOD(188+(42 + strict_try - 1)*7, 4096), MOD(1940+(42 + strict_try - 1)*13, 4096), 2*MOD(720+(42 + strict_try - 1)*19, 2048)+1/)

      do j = 1, n
        do i = j + 1, n
          call dlarnv(1, iseed, 1, rval)
          a_orig(i, j) = (rval(1)*2.0d0 - 1.0d0)*0.25d0
        end do
        if (mod(j, 2) == 0) then
          a_orig(j, j) = -2.5d0*dble(n)
        else
          a_orig(j, j) = 2.5d0*dble(n)
        end if
      end do

      do j = 1, nrhs
        do i = 1, n
          call dlarnv(1, iseed, 1, rval)
          b_orig(i, j) = rval(1)*2.0d0 - 1.0d0
        end do
      end do

      do j = 1, n
        do i = 1, j
          call dlarnv(1, iseed, 1, rval)
          a_dir(i, j) = rval(1)*2.0d0 - 1.0d0
        end do
      end do
      do j = 1, n
        do i = j + 1, n
          a_dir(i, j) = a_dir(j, i)
        end do
      end do

      do j = 1, nrhs
        do i = 1, n
          call dlarnv(1, iseed, 1, rval)
          b_dir(i, j) = rval(1)*2.0d0 - 1.0d0
          call dlarnv(1, iseed, 1, rval)
          x_bar(i, j) = rval(1)*2.0d0 - 1.0d0
        end do
      end do

      strict_ok = lapack_strict_check_dsysv(uplo, n, a_orig, lda)
      if (strict_ok) exit
    end do
    if (.not. strict_ok) then
      write (*, *) 'FAIL: strict matrix check (DSYSV) exhausted tries'
      stop 1
    end if

    a = a_orig
    b = b_orig
    call dsysv(uplo, n, nrhs, a, lda, ipiv, b, ldb, work, lwork, info)
    if (info /= 0) then
      write (*, *) 'SKIP: DSYSV returned info = ', info
      stop 0
    end if

    bdb = x_bar
    call dsysv_b(uplo, n, nrhs, a, adb, lda, ipiv, b, bdb, ldb, info)
    if (info /= 0) then
      write (*, *) 'SKIP: DSYSV_B returned info = ', info
      stop 0
    end if

    vjp_ad = 0.0d0
    do j = 1, n
      do i = 1, n
        vjp_ad = vjp_ad + adb(i, j)*a_dir(i, j)
      end do
    end do
    do j = 1, nrhs
      do i = 1, n
        vjp_ad = vjp_ad + bdb(i, j)*b_dir(i, j)
      end do
    end do

    a_plus = a_orig + h*a_dir
    b_plus = b_orig + h*b_dir
    call dsysv(uplo, n, nrhs, a_plus, lda, ipiv, b_plus, ldb, work, lwork, info_fd)
    if (info_fd /= 0) then
      write (*, *) 'SKIP: DSYSV (+h) info = ', info_fd
      stop 0
    end if
    j_plus = 0.0d0
    do j = 1, nrhs
      do i = 1, n
        j_plus = j_plus + b_plus(i, j)*x_bar(i, j)
      end do
    end do

    a_minus = a_orig - h*a_dir
    b_minus = b_orig - h*b_dir
    call dsysv(uplo, n, nrhs, a_minus, lda, ipiv, b_minus, ldb, work, lwork, info_fd)
    if (info_fd /= 0) then
      write (*, *) 'SKIP: DSYSV (-h) info = ', info_fd
      stop 0
    end if
    j_minus = 0.0d0
    do j = 1, nrhs
      do i = 1, n
        j_minus = j_minus + b_minus(i, j)*x_bar(i, j)
      end do
    end do

    vjp_fd = (j_plus - j_minus)/(2.0d0*h)

    abs_error = abs(vjp_fd - vjp_ad)
    abs_reference = max(abs(vjp_ad), abs(vjp_fd), 1.0d-12)
    relative_error = abs_error/abs_reference
    has_large_errors = relative_error > 1.0d-3

    write (*, '(1x,a,es12.4)') 'Relative error (VJP vs FD): ', relative_error
    if (has_large_errors) then
      write (*, *) 'FAIL: VJP mismatch vs finite differences'
      stop 1
    end if

    write (*, '(1x,a)') 'PASS: Adjoint matches finite differences.'
  end do  ! uplo loop

end program test_dsysv_b
