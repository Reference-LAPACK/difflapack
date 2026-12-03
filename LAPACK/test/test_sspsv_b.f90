! Scalar reverse-mode test for SSPSV_B vs central FD.
program test_sspsv_b
  use lapack_linear_test_helpers, only: lapack_strict_check_sspsv
  implicit none

  external :: sspsv, sspsv_b
  interface
    subroutine slarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      real, intent(out) :: x(*)
    end subroutine
  end interface

  integer, parameter :: n = 5, nrhs = 2, ldb = n
  integer, parameter :: npack = n*(n + 1)/2
  real, parameter :: h = 1.0e-4
  ! fail_tol: see diff-lapack/docs/LINEAR_SOLVERS.md (Reverse-mode FD checks).
  real, parameter :: fail_tol = 8.0e-2

  character(len=1) :: uplo
  character(len=1) :: uplo_values(2)
  integer :: uplo_idx
  real :: ap_temp(n*(n+1)/2)

  integer, parameter :: strict_mat_max_try = 128
  integer :: strict_try
  logical :: strict_ok

  integer :: info, info_fd, i, j, kk
  integer :: ipiv(n), iseed(4)
  real :: rval(1)

  real :: ap(npack), b(ldb, nrhs)
  real :: ap_orig(npack), b_orig(ldb, nrhs)
  real :: adb(npack), bdb(ldb, nrhs)
  real :: x_bar(ldb, nrhs)
  real :: ap_dir(npack), b_dir(ldb, nrhs)
  real :: ap_plus(npack), ap_minus(npack)
  real :: b_plus(ldb, nrhs), b_minus(ldb, nrhs)

  real :: vjp_ad, vjp_fd, j_plus, j_minus
  real :: abs_error, abs_reference, relative_error
  logical :: has_large_errors

  uplo_values(1) = 'L'
  uplo_values(2) = 'U'

  do uplo_idx = 1, 2
    uplo = uplo_values(uplo_idx)

    write (*, '(1x,a)') '========================================'
    write (*, '(1x,a)') 'Testing SSPSV_B (reverse / adjoint solve)'
    write (*, '(1x,a)') '========================================'

    strict_ok = .false.
    do strict_try = 1, strict_mat_max_try
      iseed = (/1827, MOD(1342+(42 + strict_try - 1)*7, 4096), MOD(2157+(42 + strict_try - 1)*13, 4096), 2*MOD(1809+(42 + strict_try - 1)*19, 2048)+1/)

      kk = 0
      do j = 1, n
        do i = j, n
          kk = kk + 1
          if (i == j) then
            if (mod(j, 2) == 0) then
              ap_orig(kk) = -2.5e0*real(n)
            else
              ap_orig(kk) = 2.5e0*real(n)
            end if
          else
            call slarnv(1, iseed, 1, rval)
            ap_orig(kk) = (rval(1)*2.0e0 - 1.0e0)*0.25e0
          end if
        end do
      end do

      kk = 0
      do j = 1, n
        do i = j, n
          kk = kk + 1
          call slarnv(1, iseed, 1, rval)
          ap_dir(kk) = (rval(1)*2.0e0 - 1.0e0)*0.08e0
        end do
      end do
      ! Convert ap_dir from L to U format if needed
      if (uplo == 'U') then
        ap_temp = ap_dir
        ap_dir = 0.0e0
        do j = 1, n
          do i = 1, j
            ap_dir(i + j*(j-1)/2) = ap_temp(j + (2*n-i)*(i-1)/2)
          end do
        end do
      end if

      do j = 1, nrhs
        do i = 1, n
          call slarnv(1, iseed, 1, rval)
          b_orig(i, j) = rval(1)*2.0e0 - 1.0e0
          call slarnv(1, iseed, 1, rval)
          b_dir(i, j) = rval(1)*2.0e0 - 1.0e0
          call slarnv(1, iseed, 1, rval)
          x_bar(i, j) = rval(1)*2.0e0 - 1.0e0
        end do
      end do

    ! Convert packed storage from L to U format if needed
    if (uplo == 'U') then
      ap_temp = ap_orig
      ap_orig = 0.0e0
      do j = 1, n
        do i = 1, j
          ap_orig(i + j*(j-1)/2) = ap_temp(j + (2*n-i)*(i-1)/2)
        end do
      end do
    end if

      strict_ok = lapack_strict_check_sspsv(uplo, n, ap_orig)
      if (strict_ok) exit
    end do
    if (.not. strict_ok) then
      write (*, *) 'FAIL: strict matrix check (SSPSV) exhausted tries'
      stop 1
    end if

    ap = ap_orig
    b = b_orig
    call sspsv(uplo, n, nrhs, ap, ipiv, b, ldb, info)
    if (info /= 0) then
      write (*, *) 'SKIP: SSPSV returned info = ', info
      stop 0
    end if

    bdb = x_bar
    call sspsv_b(uplo, n, nrhs, ap, adb, ipiv, b, bdb, ldb, info)
    if (info /= 0) then
      write (*, *) 'SKIP: SSPSV_B returned info = ', info
      stop 0
    end if

    vjp_ad = 0.0e0
    do kk = 1, npack
      vjp_ad = vjp_ad + adb(kk)*ap_dir(kk)
    end do
    do j = 1, nrhs
      do i = 1, n
        vjp_ad = vjp_ad + bdb(i, j)*b_dir(i, j)
      end do
    end do

    ap_plus = ap_orig + h*ap_dir
    b_plus = b_orig + h*b_dir
    call sspsv(uplo, n, nrhs, ap_plus, ipiv, b_plus, ldb, info_fd)
    if (info_fd /= 0) then
      write (*, *) 'SKIP: SSPSV (+h) info = ', info_fd
      stop 0
    end if
    j_plus = 0.0e0
    do j = 1, nrhs
      do i = 1, n
        j_plus = j_plus + b_plus(i, j)*x_bar(i, j)
      end do
    end do

    ap_minus = ap_orig - h*ap_dir
    b_minus = b_orig - h*b_dir
    call sspsv(uplo, n, nrhs, ap_minus, ipiv, b_minus, ldb, info_fd)
    if (info_fd /= 0) then
      write (*, *) 'SKIP: SSPSV (-h) info = ', info_fd
      stop 0
    end if
    j_minus = 0.0e0
    do j = 1, nrhs
      do i = 1, n
        j_minus = j_minus + b_minus(i, j)*x_bar(i, j)
      end do
    end do

    vjp_fd = (j_plus - j_minus)/(2.0e0*h)

    abs_error = abs(vjp_fd - vjp_ad)
    abs_reference = max(abs(vjp_ad), abs(vjp_fd), 1.0e-6)
    relative_error = abs_error/abs_reference
    has_large_errors = relative_error > fail_tol

    write (*, '(1x,a,es12.4)') 'Relative error (VJP vs FD): ', relative_error
    if (has_large_errors) then
      write (*, *) 'FAIL: VJP mismatch vs finite differences'
      stop 1
    end if

    write (*, '(1x,a)') 'PASS: Adjoint matches finite differences.'
  end do  ! uplo loop

end program test_sspsv_b
