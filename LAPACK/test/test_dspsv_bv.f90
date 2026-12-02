! Vector reverse-mode test for DSPSV_BV vs DSPSV_B and FD.
program test_dspsv_bv
  use lapack_linear_test_helpers, only: lapack_strict_check_dspsv
  implicit none

  integer, parameter :: n = 5, nrhs = 2, ldb = n, ndir = 3
  integer, parameter :: npack = n*(n + 1)/2
  double precision, parameter :: h = 1.0d-6
  ! fail_tol (BV parity + FD): see diff-lapack/docs/LINEAR_SOLVERS.md (Reverse-mode FD checks).
  double precision, parameter :: fail_tol = 1.3d-1

  character(len=1) :: uplo
  character(len=1) :: uplo_values(2)
  integer :: uplo_idx
  double precision :: ap_temp(n*(n+1)/2)

  integer, parameter :: strict_mat_max_try = 128
  integer :: strict_try
  logical :: strict_ok

  external :: dspsv, dspsv_b, dspsv_bv
  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
    end subroutine
  end interface

  integer :: info, info_fd, i, j, idir, kk
  integer :: ipiv(n), iseed(4)
  double precision :: rval(1)

  double precision :: ap(npack), b(ldb, nrhs)
  double precision :: ap_orig(npack), b_orig(ldb, nrhs)
  double precision :: adb_bv(ndir, npack), adb_ref(ndir, npack)
  double precision :: adb1(npack)
  double precision :: b_wrk(ldb, nrhs)
  double precision :: bdb(ndir, ldb, nrhs)
  double precision :: x_bar(ndir, ldb, nrhs)

  double precision :: ap_dir(npack), b_dir(ldb, nrhs)
  double precision :: ap_plus(npack), ap_minus(npack)
  double precision :: b_plus(ldb, nrhs), b_minus(ldb, nrhs)

  double precision :: vjp_ad, vjp_fd, j_plus, j_minus
  double precision :: abs_error, abs_reference, relative_error
  double precision :: err_a, err_b, max_err_ab, max_err_fd
  logical :: suite_ok

  uplo_values(1) = 'L'
  uplo_values(2) = 'U'

  do uplo_idx = 1, 2
    uplo = uplo_values(uplo_idx)

    write (*, '(1x,a)') '========================================'
    write (*, '(1x,a)') 'Testing DSPSV_BV (vector reverse)'
    write (*, '(1x,a)') '========================================'

    strict_ok = .false.
    do strict_try = 1, strict_mat_max_try
      iseed = (/1199, MOD(2885+(42 + strict_try - 1)*7, 4096), MOD(1976+(42 + strict_try - 1)*13, 4096), 2*MOD(1793+(42 + strict_try - 1)*19, 2048)+1/)

      kk = 0
      do j = 1, n
        do i = j, n
          kk = kk + 1
          if (i == j) then
            if (mod(j, 2) == 0) then
              ap_orig(kk) = -2.5d0*dble(n)
            else
              ap_orig(kk) = 2.5d0*dble(n)
            end if
          else
            call dlarnv(1, iseed, 1, rval)
            ap_orig(kk) = (rval(1)*2.0d0 - 1.0d0)*0.25d0
          end if
        end do
      end do

      do j = 1, nrhs
        do i = 1, n
          call dlarnv(1, iseed, 1, rval)
          b_orig(i, j) = rval(1)*2.0d0 - 1.0d0
        end do
      end do

      do idir = 1, ndir
        do j = 1, nrhs
          do i = 1, n
            call dlarnv(1, iseed, 1, rval)
            x_bar(idir, i, j) = rval(1)*2.0d0 - 1.0d0
          end do
        end do
      end do

    ! Convert packed storage from L to U format if needed
    if (uplo == 'U') then
      ap_temp = ap_orig
      ap_orig = 0.0d0
      do j = 1, n
        do i = 1, j
          ap_orig(i + j*(j-1)/2) = ap_temp(j + (2*n-i)*(i-1)/2)
        end do
      end do
    end if

      strict_ok = lapack_strict_check_dspsv(uplo, n, ap_orig)
      if (strict_ok) exit
    end do
    if (.not. strict_ok) then
      write (*, *) 'FAIL: strict matrix check (DSPSV) exhausted tries'
      stop 1
    end if

    ap = ap_orig
    b = b_orig
    call dspsv(uplo, n, nrhs, ap, ipiv, b, ldb, info)
    if (info /= 0) then
      write (*, *) 'SKIP: DSPSV returned info = ', info
      stop 0
    end if

    suite_ok = .true.

    bdb = x_bar
    call dspsv_bv(uplo, n, npack, nrhs, ap, adb_bv, ipiv, b, bdb, ldb, info, ndir)
    if (info /= 0) then
      write (*, *) 'FAIL: DSPSV_BV returned info = ', info
      stop 1
    end if

    max_err_ab = 0.0d0
    do idir = 1, ndir
      b_wrk(:, :) = x_bar(idir, :, :)
      call dspsv_b(uplo, n, nrhs, ap, adb1, ipiv, b, b_wrk, ldb, info)
      if (info /= 0) then
        write (*, *) 'FAIL: DSPSV_B ref info = ', info
        stop 1
      end if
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

    write (*, '(1x,a,es12.4)') 'Max |BV - scalar B| (AP_bar and B_bar): ', max_err_ab
    if (max_err_ab > fail_tol) then
      write (*, *) 'FAIL: DSPSV_BV does not match DSPSV_B per direction'
      suite_ok = .false.
    end if

    max_err_fd = 0.0d0
    do idir = 1, ndir
      do kk = 1, npack
        call dlarnv(1, iseed, 1, rval)
        ap_dir(kk) = rval(1)*2.0d0 - 1.0d0
      end do
      ! Convert ap_dir from L to U format if needed
      if (uplo == 'U') then
        ap_temp = ap_dir
        ap_dir = 0.0d0
        do j = 1, n
          do i = 1, j
            ap_dir(i + j*(j-1)/2) = ap_temp(j + (2*n-i)*(i-1)/2)
          end do
        end do
      end if
      do j = 1, nrhs
        do i = 1, n
          call dlarnv(1, iseed, 1, rval)
          b_dir(i, j) = rval(1)*2.0d0 - 1.0d0
        end do
      end do

      b_wrk(:, :) = x_bar(idir, :, :)
      call dspsv_b(uplo, n, nrhs, ap, adb1, ipiv, b, b_wrk, ldb, info)
      if (info /= 0) then
        write (*, *) 'SKIP: DSPSV_B for FD prep info = ', info
        stop 0
      end if
      adb_ref(idir, 1:npack) = adb1(1:npack)
      bdb(idir, :, :) = b_wrk(:, :)

      vjp_ad = 0.0d0
      do kk = 1, npack
        vjp_ad = vjp_ad + adb1(kk)*ap_dir(kk)
      end do
      do j = 1, nrhs
        do i = 1, n
          vjp_ad = vjp_ad + bdb(idir, i, j)*b_dir(i, j)
        end do
      end do

      ap_plus = ap_orig + h*ap_dir
      b_plus = b_orig + h*b_dir
      call dspsv(uplo, n, nrhs, ap_plus, ipiv, b_plus, ldb, info_fd)
      if (info_fd /= 0) then
        write (*, *) 'SKIP: DSPSV (+h) info = ', info_fd
        stop 0
      end if
      j_plus = 0.0d0
      do j = 1, nrhs
        do i = 1, n
          j_plus = j_plus + b_plus(i, j)*x_bar(idir, i, j)
        end do
      end do

      ap_minus = ap_orig - h*ap_dir
      b_minus = b_orig - h*b_dir
      call dspsv(uplo, n, nrhs, ap_minus, ipiv, b_minus, ldb, info_fd)
      if (info_fd /= 0) then
        write (*, *) 'SKIP: DSPSV (-h) info = ', info_fd
        stop 0
      end if
      j_minus = 0.0d0
      do j = 1, nrhs
        do i = 1, n
          j_minus = j_minus + b_minus(i, j)*x_bar(idir, i, j)
        end do
      end do

      vjp_fd = (j_plus - j_minus)/(2.0d0*h)
      abs_error = abs(vjp_fd - vjp_ad)
      abs_reference = max(abs(vjp_ad), abs(vjp_fd), 1.0d-12)
      relative_error = abs_error/abs_reference
      max_err_fd = max(max_err_fd, relative_error)
    end do

    write (*, '(1x,a,es12.4)') 'Max relative error VJP vs FD (per idir): ', max_err_fd
    if (max_err_fd > fail_tol) then
      write (*, *) 'FAIL: VJP vs FD mismatch'
      suite_ok = .false.
    end if

    if (.not. suite_ok) stop 1
    write (*, '(1x,a)') 'PASS: DSPSV_BV matches DSPSV_B and FD checks.'
  end do  ! uplo loop

end program test_dspsv_bv
