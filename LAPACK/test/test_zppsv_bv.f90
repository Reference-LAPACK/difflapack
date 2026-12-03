! Vector reverse-mode test for ZPPSV_BV vs ZPPSV_B and FD.
program test_zppsv_bv
  use lapack_linear_test_helpers, only: lapack_strict_check_zppsv
  implicit none

  integer, parameter :: n = 5, nrhs = 2, ldb = n, ndir = 3
  integer, parameter :: npack = n * (n + 1) / 2
  double precision, parameter :: h = 1.0d-6
  double precision, parameter :: fail_tol = 8.0d-2
  character(len=1) :: uplo
  character(len=1) :: uplo_values(2)
  integer :: uplo_idx
  double complex :: ap_temp(n*(n+1)/2)

  integer, parameter :: strict_mat_max_try = 128
  integer :: strict_try
  logical :: strict_ok

  external :: zppsv, zppsv_b, zppsv_bv
  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
    end subroutine
  end interface

  integer :: info, info_fd, i, j, idir, kk
  integer :: iseed(4)
  double precision :: rr(1), ri(1)

  complex*16 :: ap(npack), b(ldb, nrhs)
  complex*16 :: ap_orig(npack), b_orig(ldb, nrhs)
  complex*16 :: adb_bv(ndir, npack), adb_ref(ndir, npack)
  complex*16 :: adb1(npack)
  complex*16 :: b_wrk(ldb, nrhs)
  complex*16 :: bdb(ndir, ldb, nrhs)
  complex*16 :: x_bar(ndir, ldb, nrhs)
  complex*16 :: ap_dir(npack), b_dir(ldb, nrhs)
  complex*16 :: ap_plus(npack), ap_minus(npack)
  complex*16 :: b_plus(ldb, nrhs), b_minus(ldb, nrhs)

  double precision :: vjp_ad, vjp_fd, j_plus, j_minus
  double precision :: abs_error, abs_reference, relative_error
  double precision :: err_a, err_b, max_err_ab, max_err_fd
  logical :: suite_ok

  uplo_values(1) = 'L'
  uplo_values(2) = 'U'

  do uplo_idx = 1, 2
    uplo = uplo_values(uplo_idx)

    strict_ok = .false.
    do strict_try = 1, strict_mat_max_try
      iseed = (/3322, MOD(2957+(42 + strict_try - 1)*7, 4096), MOD(3020+(42 + strict_try - 1)*13, 4096), 2*MOD(651+(42 + strict_try - 1)*19, 2048)+1/)

      kk = 0
      do j = 1, n
        do i = j, n
          kk = kk + 1
          if (i == j) then
            call dlarnv(1, iseed, 1, rr)
            ap_orig(kk) = cmplx(5.0d0 * dble(n) + rr(1), 0.0d0, 8)
          else
            call dlarnv(1, iseed, 1, rr); call dlarnv(1, iseed, 1, ri)
            ap_orig(kk) = cmplx((rr(1) * 2.0d0 - 1.0d0) * 0.25d0, (ri(1) * 2.0d0 - 1.0d0) * 0.25d0, 8)
          end if
        end do
      end do

      do j = 1, nrhs
        do i = 1, n
          call dlarnv(1, iseed, 1, rr); call dlarnv(1, iseed, 1, ri)
          b_orig(i, j) = cmplx(rr(1) * 2.0d0 - 1.0d0, ri(1) * 2.0d0 - 1.0d0, 8)
        end do
      end do

      do idir = 1, ndir
        do j = 1, nrhs
          do i = 1, n
            call dlarnv(1, iseed, 1, rr); call dlarnv(1, iseed, 1, ri)
            x_bar(idir, i, j) = cmplx(rr(1) * 2.0d0 - 1.0d0, ri(1) * 2.0d0 - 1.0d0, 8)
          end do
        end do
      end do

    ! Convert packed storage from L to U format if needed
    if (uplo == 'U') then
      ap_temp = ap_orig
      ap_orig = (0.0d0,0.0d0)
      do j = 1, n
        do i = 1, j
          ap_orig(i + j*(j-1)/2) = conjg(ap_temp(j + (2*n-i)*(i-1)/2))
        end do
      end do
    end if

      strict_ok = lapack_strict_check_zppsv(uplo, n, ap_orig)
      if (strict_ok) exit
    end do
    if (.not. strict_ok) stop 1

    ap = ap_orig
    b = b_orig
    call zppsv(uplo, n, nrhs, ap, b, ldb, info)
    if (info /= 0) stop 0

    suite_ok = .true.

    bdb = x_bar
    call zppsv_bv(uplo, n, npack, nrhs, ap, adb_bv, b, bdb, ldb, info, ndir)
    if (info /= 0) stop 1

    max_err_ab = 0.0d0
    do idir = 1, ndir
      b_wrk(:, :) = x_bar(idir, :, :)
      call zppsv_b(uplo, n, nrhs, ap, adb1, b, b_wrk, ldb, info)
      if (info /= 0) stop 1
      adb_ref(idir, 1:npack) = adb1(1:npack)
      err_a = 0.0d0
      err_b = 0.0d0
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

    max_err_fd = 0.0d0
    do idir = 1, ndir
      kk = 0
      do j = 1, n
        do i = j, n
          kk = kk + 1
          call dlarnv(1, iseed, 1, rr); call dlarnv(1, iseed, 1, ri)
          if (i == j) then
            ap_dir(kk) = cmplx((rr(1) * 2.0d0 - 1.0d0) * 0.08d0, 0.0d0, 8)
          else
            ap_dir(kk) = cmplx((rr(1) * 2.0d0 - 1.0d0) * 0.08d0, (ri(1) * 2.0d0 - 1.0d0) * 0.08d0, 8)
          end if
        end do
      end do
      ! Convert ap_dir from L to U format if needed
      if (uplo == 'U') then
        ap_temp = ap_dir
        ap_dir = (0.0d0,0.0d0)
        do j = 1, n
          do i = 1, j
            ap_dir(i + j*(j-1)/2) = dconjg(ap_temp(j + (2*n-i)*(i-1)/2))
          end do
        end do
      end if
      do j = 1, nrhs
        do i = 1, n
          call dlarnv(1, iseed, 1, rr); call dlarnv(1, iseed, 1, ri)
          b_dir(i, j) = cmplx(rr(1) * 2.0d0 - 1.0d0, ri(1) * 2.0d0 - 1.0d0, 8)
        end do
      end do

      b_wrk(:, :) = x_bar(idir, :, :)
      call zppsv_b(uplo, n, nrhs, ap, adb1, b, b_wrk, ldb, info)
      if (info /= 0) stop 0
      adb_ref(idir, 1:npack) = adb1(1:npack)
      bdb(idir, :, :) = b_wrk(:, :)

      vjp_ad = 0.0d0
      do kk = 1, npack
        vjp_ad = vjp_ad + dble(real(dconjg(adb1(kk)) * ap_dir(kk)))
      end do
      do j = 1, nrhs
        do i = 1, n
          vjp_ad = vjp_ad + dble(real(dconjg(bdb(idir, i, j)) * b_dir(i, j)))
        end do
      end do

      ap_plus = ap_orig + h * ap_dir
      b_plus = b_orig + h * b_dir
      call zppsv(uplo, n, nrhs, ap_plus, b_plus, ldb, info_fd)
      if (info_fd /= 0) stop 0
      j_plus = 0.0d0
      do j = 1, nrhs
        do i = 1, n
          j_plus = j_plus + dble(real(dconjg(b_plus(i, j)) * x_bar(idir, i, j)))
        end do
      end do

      ap_minus = ap_orig - h * ap_dir
      b_minus = b_orig - h * b_dir
      call zppsv(uplo, n, nrhs, ap_minus, b_minus, ldb, info_fd)
      if (info_fd /= 0) stop 0
      j_minus = 0.0d0
      do j = 1, nrhs
        do i = 1, n
          j_minus = j_minus + dble(real(dconjg(b_minus(i, j)) * x_bar(idir, i, j)))
        end do
      end do

      vjp_fd = (j_plus - j_minus) / (2.0d0 * h)
      abs_error = abs(vjp_fd - vjp_ad)
      abs_reference = max(abs(vjp_ad), abs(vjp_fd), 1.0d-12)
      relative_error = abs_error / abs_reference
      max_err_fd = max(max_err_fd, relative_error)
    end do
    if (max_err_fd > fail_tol) suite_ok = .false.

    if (.not. suite_ok) stop 1
  end do  ! uplo loop


  write (*, '(1x,a,es12.4)') 'Max |BV - scalar| err: ', max_err_ab
  write (*, '(1x,a,es12.4)') 'Max rel err (VJP vs FD): ', max_err_fd

end program test_zppsv_bv
