! Vector reverse-mode test for CPPSV_BV vs CPPSV_B and FD.
program test_cppsv_bv
  use lapack_linear_test_helpers, only: lapack_strict_check_cppsv
  implicit none

  integer, parameter :: n = 5, nrhs = 2, ldb = n, ndir = 3
  integer, parameter :: npack = n * (n + 1) / 2
  real, parameter :: h = 1.0e-4
  real, parameter :: fail_tol = 8.0e-2
  character(len=1) :: uplo
  character(len=1) :: uplo_values(2)
  integer :: uplo_idx
  complex :: ap_temp(n*(n+1)/2)

  integer, parameter :: strict_mat_max_try = 128
  integer :: strict_try
  logical :: strict_ok

  external :: cppsv, cppsv_b, cppsv_bv
  interface
    subroutine slarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      real, intent(out) :: x(*)
    end subroutine
  end interface

  integer :: info, info_fd, i, j, idir, kk
  integer :: iseed(4)
  real :: rr(1), ri(1)

  complex :: ap(npack), b(ldb, nrhs)
  complex :: ap_orig(npack), b_orig(ldb, nrhs)
  complex :: adb_bv(ndir, npack), adb_ref(ndir, npack)
  complex :: adb1(npack)
  complex :: b_wrk(ldb, nrhs)
  complex :: bdb(ndir, ldb, nrhs)
  complex :: x_bar(ndir, ldb, nrhs)
  complex :: ap_dir(npack), b_dir(ldb, nrhs)
  complex :: ap_plus(npack), ap_minus(npack)
  complex :: b_plus(ldb, nrhs), b_minus(ldb, nrhs)

  real :: vjp_ad, vjp_fd, j_plus, j_minus
  real :: abs_error, abs_reference, relative_error
  real :: err_a, err_b, max_err_ab, max_err_fd
  logical :: suite_ok

  uplo_values(1) = 'L'
  uplo_values(2) = 'U'

  do uplo_idx = 1, 2
    uplo = uplo_values(uplo_idx)

    strict_ok = .false.
    do strict_try = 1, strict_mat_max_try
      iseed = (/1122, MOD(693+(42 + strict_try - 1)*7, 4096), MOD(697+(42 + strict_try - 1)*13, 4096), 2*MOD(1687+(42 + strict_try - 1)*19, 2048)+1/)

      kk = 0
      do j = 1, n
        do i = j, n
          kk = kk + 1
          if (i == j) then
            call slarnv(1, iseed, 1, rr)
            ap_orig(kk) = cmplx(5.0e0 * real(n) + rr(1), 0.0e0, 4)
          else
            call slarnv(1, iseed, 1, rr); call slarnv(1, iseed, 1, ri)
            ap_orig(kk) = cmplx((rr(1) * 2.0e0 - 1.0e0) * 0.25e0, (ri(1) * 2.0e0 - 1.0e0) * 0.25e0, 4)
          end if
        end do
      end do

      do j = 1, nrhs
        do i = 1, n
          call slarnv(1, iseed, 1, rr); call slarnv(1, iseed, 1, ri)
          b_orig(i, j) = cmplx(rr(1) * 2.0e0 - 1.0e0, ri(1) * 2.0e0 - 1.0e0, 4)
        end do
      end do

      do idir = 1, ndir
        do j = 1, nrhs
          do i = 1, n
            call slarnv(1, iseed, 1, rr); call slarnv(1, iseed, 1, ri)
            x_bar(idir, i, j) = cmplx(rr(1) * 2.0e0 - 1.0e0, ri(1) * 2.0e0 - 1.0e0, 4)
          end do
        end do
      end do

    ! Convert packed storage from L to U format if needed
    if (uplo == 'U') then
      ap_temp = ap_orig
      ap_orig = (0.0e0,0.0e0)
      do j = 1, n
        do i = 1, j
          ap_orig(i + j*(j-1)/2) = conjg(ap_temp(j + (2*n-i)*(i-1)/2))
        end do
      end do
    end if

      strict_ok = lapack_strict_check_cppsv(uplo, n, ap_orig)
      if (strict_ok) exit
    end do
    if (.not. strict_ok) stop 1

    ap = ap_orig
    b = b_orig
    call cppsv(uplo, n, nrhs, ap, b, ldb, info)
    if (info /= 0) stop 0

    suite_ok = .true.

    bdb = x_bar
    call cppsv_bv(uplo, n, npack, nrhs, ap, adb_bv, b, bdb, ldb, info, ndir)
    if (info /= 0) stop 1

    max_err_ab = 0.0e0
    do idir = 1, ndir
      b_wrk(:, :) = x_bar(idir, :, :)
      call cppsv_b(uplo, n, nrhs, ap, adb1, b, b_wrk, ldb, info)
      if (info /= 0) stop 1
      adb_ref(idir, 1:npack) = adb1(1:npack)
      err_a = 0.0e0
      err_b = 0.0e0
      do kk = 1, npack
        err_a = max(err_a, abs(adb_bv(idir, kk) - adb_ref(idir, kk)))
      end do
      do j = 1, nrhs
        do i = 1, n
          err_b = max(err_b, abs(bdb(idir, i, j) - b_wrk(i, j)))
        end do
      end do
      max_err_ab = max(max_err_ab, err_a, err_b)
    end do
    if (max_err_ab > fail_tol) suite_ok = .false.

    max_err_fd = 0.0e0
    do idir = 1, ndir
      kk = 0
      do j = 1, n
        do i = j, n
          kk = kk + 1
          call slarnv(1, iseed, 1, rr); call slarnv(1, iseed, 1, ri)
          if (i == j) then
            ap_dir(kk) = cmplx((rr(1) * 2.0e0 - 1.0e0) * 0.08e0, 0.0e0, 4)
          else
            ap_dir(kk) = cmplx((rr(1) * 2.0e0 - 1.0e0) * 0.08e0, (ri(1) * 2.0e0 - 1.0e0) * 0.08e0, 4)
          end if
        end do
      end do
      ! Convert ap_dir from L to U format if needed
      if (uplo == 'U') then
        ap_temp = ap_dir
        ap_dir = (0.0e0,0.0e0)
        do j = 1, n
          do i = 1, j
            ap_dir(i + j*(j-1)/2) = conjg(ap_temp(j + (2*n-i)*(i-1)/2))
          end do
        end do
      end if
      do j = 1, nrhs
        do i = 1, n
          call slarnv(1, iseed, 1, rr); call slarnv(1, iseed, 1, ri)
          b_dir(i, j) = cmplx(rr(1) * 2.0e0 - 1.0e0, ri(1) * 2.0e0 - 1.0e0, 4)
        end do
      end do

      b_wrk(:, :) = x_bar(idir, :, :)
      call cppsv_b(uplo, n, nrhs, ap, adb1, b, b_wrk, ldb, info)
      if (info /= 0) stop 0
      adb_ref(idir, 1:npack) = adb1(1:npack)
      bdb(idir, :, :) = b_wrk(:, :)

      vjp_ad = 0.0e0
      do kk = 1, npack
        vjp_ad = vjp_ad + real(real(conjg(adb1(kk)) * ap_dir(kk)))
      end do
      do j = 1, nrhs
        do i = 1, n
          vjp_ad = vjp_ad + real(real(conjg(bdb(idir, i, j)) * b_dir(i, j)))
        end do
      end do

      ap_plus = ap_orig + h * ap_dir
      b_plus = b_orig + h * b_dir
      call cppsv(uplo, n, nrhs, ap_plus, b_plus, ldb, info_fd)
      if (info_fd /= 0) stop 0
      j_plus = 0.0e0
      do j = 1, nrhs
        do i = 1, n
          j_plus = j_plus + real(real(conjg(b_plus(i, j)) * x_bar(idir, i, j)))
        end do
      end do

      ap_minus = ap_orig - h * ap_dir
      b_minus = b_orig - h * b_dir
      call cppsv(uplo, n, nrhs, ap_minus, b_minus, ldb, info_fd)
      if (info_fd /= 0) stop 0
      j_minus = 0.0e0
      do j = 1, nrhs
        do i = 1, n
          j_minus = j_minus + real(real(conjg(b_minus(i, j)) * x_bar(idir, i, j)))
        end do
      end do

      vjp_fd = (j_plus - j_minus) / (2.0e0 * h)
      abs_error = abs(vjp_fd - vjp_ad)
      abs_reference = max(abs(vjp_ad), abs(vjp_fd), 1.0e-12)
      relative_error = abs_error / abs_reference
      max_err_fd = max(max_err_fd, relative_error)
    end do
    if (max_err_fd > fail_tol) suite_ok = .false.

    if (.not. suite_ok) stop 1
  end do  ! uplo loop


  write (*, '(1x,a,es12.4)') 'Max |BV - scalar| err: ', max_err_ab
  write (*, '(1x,a,es12.4)') 'Max rel err (VJP vs FD): ', max_err_fd

end program test_cppsv_bv
