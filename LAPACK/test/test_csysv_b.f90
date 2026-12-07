! Scalar reverse-mode test for CSYSV_B (complex symmetric indefinite).
program test_csysv_b
  use lapack_linear_test_helpers, only: lapack_strict_check_csysv
  implicit none

  external :: csysv, csysv_b
  interface
    subroutine slarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      real, intent(out) :: x(*)
    end subroutine
  end interface

  integer, parameter :: n = 5, nrhs = 2, lda = n, ldb = n
  integer, parameter :: lwork = max(1, 100 * n)
  real, parameter :: h = 1.0e-3
  real, parameter :: fail_tol = 2.5e-2
  character(len=1) :: uplo
  character(len=1) :: uplo_values(2)
  integer :: uplo_idx

  integer, parameter :: strict_mat_max_try = 128
  integer :: strict_try
  logical :: strict_ok

  integer :: info, info_fd, i, j
  integer :: ipiv(n), iseed(4)
  real :: rr(1), ri(1)
  complex :: work(lwork)

  complex :: a(lda, n), b(ldb, nrhs)
  complex :: a_orig(lda, n), b_orig(ldb, nrhs)
  complex :: adb(lda, n), bdb(ldb, nrhs)
  complex :: x_bar(ldb, nrhs)
  complex :: a_dir(lda, n), b_dir(ldb, nrhs)
  complex :: a_plus(lda, n), a_minus(lda, n)
  complex :: b_plus(ldb, nrhs), b_minus(ldb, nrhs)

  real :: vjp_ad, vjp_fd, j_plus, j_minus
  real :: abs_error, abs_reference, relative_error
  logical :: has_large_errors

  uplo_values(1) = 'L'
  uplo_values(2) = 'U'

  do uplo_idx = 1, 2
    uplo = uplo_values(uplo_idx)

    ! Make a_orig fully symmetric (fill both triangles)
    do j = 1, n
      do i = j + 1, n
        a_orig(j, i) = a_orig(i, j)
      end do
    end do

    strict_ok = .false.
    do strict_try = 1, strict_mat_max_try
      iseed = (/3195, MOD(643+(42 + strict_try - 1)*7, 4096), MOD(732+(42 + strict_try - 1)*13, 4096), 2*MOD(171+(42 + strict_try - 1)*19, 2048)+1/)

      do j = 1, n
        do i = j, n
          if (i == j) then
            if (mod(j, 2) == 0) then
              a_orig(i, j) = cmplx(-2.5e0 * real(n), 0.0e0, 4)
            else
              a_orig(i, j) = cmplx(2.5e0 * real(n), 0.0e0, 4)
            end if
          else
            call slarnv(1, iseed, 1, rr); call slarnv(1, iseed, 1, ri)
            a_orig(i, j) = cmplx((rr(1) * 2.0e0 - 1.0e0) * 0.25e0, (ri(1) * 2.0e0 - 1.0e0) * 0.25e0, 4)
          end if
        end do
      end do
      do j = 1, n
        do i = 1, j - 1
          a_orig(i, j) = a_orig(j, i)
        end do
      end do

      do j = 1, nrhs
        do i = 1, n
          call slarnv(1, iseed, 1, rr); call slarnv(1, iseed, 1, ri)
          b_orig(i, j) = cmplx(rr(1) * 2.0e0 - 1.0e0, ri(1) * 2.0e0 - 1.0e0, 4)
        end do
      end do

      do j = 1, n
        do i = j, n
          if (i == j) then
            call slarnv(1, iseed, 1, rr)
            a_dir(i, j) = cmplx((rr(1) * 2.0e0 - 1.0e0) * 0.08e0, 0.0e0, 4)
          else
            call slarnv(1, iseed, 1, rr); call slarnv(1, iseed, 1, ri)
            a_dir(i, j) = cmplx((rr(1) * 2.0e0 - 1.0e0) * 0.08e0, (ri(1) * 2.0e0 - 1.0e0) * 0.08e0, 4)
          end if
        end do
      end do
      do j = 1, n
        do i = 1, j - 1
          a_dir(i, j) = a_dir(j, i)
        end do
      end do

      do j = 1, nrhs
        do i = 1, n
          call slarnv(1, iseed, 1, rr); call slarnv(1, iseed, 1, ri)
          b_dir(i, j) = cmplx(rr(1) * 2.0e0 - 1.0e0, ri(1) * 2.0e0 - 1.0e0, 4)
          call slarnv(1, iseed, 1, rr); call slarnv(1, iseed, 1, ri)
          x_bar(i, j) = cmplx(rr(1) * 2.0e0 - 1.0e0, ri(1) * 2.0e0 - 1.0e0, 4)
        end do
      end do

      strict_ok = lapack_strict_check_csysv(uplo, n, a_orig, lda)
      if (strict_ok) exit
    end do
    if (.not. strict_ok) stop 1

    a = a_orig
    b = b_orig
    call csysv(uplo, n, nrhs, a, lda, ipiv, b, ldb, work, lwork, info)
    if (info /= 0) stop 0

    bdb = x_bar
    call csysv_b(uplo, n, nrhs, a, adb, lda, ipiv, b, bdb, ldb, info)
    if (info /= 0) stop 0

    vjp_ad = 0.0e0
    do j = 1, n
      do i = 1, n
        vjp_ad = vjp_ad + real(real(conjg(adb(i, j)) * a_dir(i, j)))
      end do
    end do
    do j = 1, nrhs
      do i = 1, n
        vjp_ad = vjp_ad + real(real(conjg(bdb(i, j)) * b_dir(i, j)))
      end do
    end do

    a_plus = a_orig + h * a_dir
    b_plus = b_orig + h * b_dir
    call csysv(uplo, n, nrhs, a_plus, lda, ipiv, b_plus, ldb, work, lwork, info_fd)
    if (info_fd /= 0) stop 0
    j_plus = 0.0e0
    do j = 1, nrhs
      do i = 1, n
        j_plus = j_plus + real(real(conjg(b_plus(i, j)) * x_bar(i, j)))
      end do
    end do

    a_minus = a_orig - h * a_dir
    b_minus = b_orig - h * b_dir
    call csysv(uplo, n, nrhs, a_minus, lda, ipiv, b_minus, ldb, work, lwork, info_fd)
    if (info_fd /= 0) stop 0
    j_minus = 0.0e0
    do j = 1, nrhs
      do i = 1, n
        j_minus = j_minus + real(real(conjg(b_minus(i, j)) * x_bar(i, j)))
      end do
    end do

    vjp_fd = (j_plus - j_minus) / (2.0e0 * h)
    abs_error = abs(vjp_fd - vjp_ad)
    abs_reference = max(abs(vjp_ad), abs(vjp_fd), 1.0e-12)
    relative_error = abs_error / abs_reference
    has_large_errors = relative_error > fail_tol
    if (has_large_errors) stop 1
  end do  ! uplo loop


  write (*, '(1x,a,es12.4)') 'Max rel err (VJP vs FD): ', relative_error

end program test_csysv_b
