! Vector reverse: ZPOTRS_BV vs ZPOTRS_B and FD.
program test_zpotrs_bv
  use lapack_linear_test_helpers, only: lapack_strict_check_zposv
  implicit none
  integer, parameter :: n = 5, nrhs = 2, lda = n, ldb = n, ndir = 3
  double precision, parameter :: h = 1.0d-6
  double precision, parameter :: fail_tol = 5.0d-2
  character(len=1), parameter :: uplo = 'L'
  integer, parameter :: strict_mat_max_try = 128
  integer :: strict_try, info, info_fd, i, j, idir
  logical :: strict_ok, suite_ok
  integer :: iseed(4)
  double precision :: rr(1), ri(1)
  complex*16 :: a(lda, n), b(ldb, nrhs)
  complex*16 :: a_orig(lda, n), b_orig(ldb, nrhs)
  complex*16 :: adb_bv(ndir, lda, n), bdb(ndir, ldb, nrhs), adb_ref(ndir, lda, n)
  complex*16 :: b_wrk(ldb, nrhs), x_bar(ndir, ldb, nrhs)
  complex*16 :: adb_tmp(lda, n)
  complex*16 :: a_dir(lda, n), b_dir(ldb, nrhs)
  complex*16 :: a_plus(lda, n), a_minus(lda, n), b_plus(ldb, nrhs), b_minus(ldb, nrhs)
  double precision :: vjp_ad, vjp_fd, j_plus, j_minus, abs_error, abs_reference, relative_error
  double precision :: err_a, err_b, max_err_ab, max_err_fd
  external :: zpotrf, zpotrs, zpotrs_b, zpotrs_bv, zposv
  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
    end subroutine
  end interface

  strict_ok = .false.
  do strict_try = 1, strict_mat_max_try
    iseed = (/2450, MOD(552+(42 + strict_try - 1)*7, 4096), MOD(2504+(42 + strict_try - 1)*13, 4096), 2*MOD(266+(42 + strict_try - 1)*19, 2048)+1/)
    do j = 1, n
      do i = j, n
        if (i == j) then
          call dlarnv(1, iseed, 1, rr)
          a_orig(i, j) = cmplx(dble(n) + rr(1), 0.0d0, 8)
        else
          call dlarnv(1, iseed, 1, rr); call dlarnv(1, iseed, 1, ri)
          a_orig(i, j) = cmplx((rr(1) * 2.0e0 - 1.0e0) * 0.3e0, (ri(1) * 2.0e0 - 1.0e0) * 0.3e0, 8)
        end if
      end do
    end do
    do j = 1, n
      do i = 1, j - 1
        a_orig(i, j) = conjg(a_orig(j, i))
      end do
    end do
    do j = 1, nrhs
      do i = 1, n
        call dlarnv(1, iseed, 1, rr); call dlarnv(1, iseed, 1, ri)
        b_orig(i, j) = cmplx(rr(1) * 2.0e0 - 1.0e0, ri(1) * 2.0e0 - 1.0e0, 8)
      end do
    end do
    do idir = 1, ndir
      do j = 1, nrhs
        do i = 1, n
          call dlarnv(1, iseed, 1, rr); call dlarnv(1, iseed, 1, ri)
          x_bar(idir, i, j) = cmplx(rr(1) * 2.0e0 - 1.0e0, ri(1) * 2.0e0 - 1.0e0, 8)
        end do
      end do
    end do
    strict_ok = lapack_strict_check_zposv(n, a_orig, lda)
    if (strict_ok) exit
  end do
  if (.not. strict_ok) stop 1

  a = a_orig
  call zpotrf(uplo, n, a, lda, info)
  if (info /= 0) stop 0

  suite_ok = .true.
  b = b_orig
  call zpotrs(uplo, n, nrhs, a, lda, b, ldb, info)
  if (info /= 0) stop 1

  bdb = x_bar
  call zpotrs_bv(uplo, n, nrhs, a, adb_bv, lda, b, bdb, ldb, info, ndir)
  if (info /= 0) stop 1

  max_err_ab = 0.0d0
  do idir = 1, ndir
    b_wrk(:, :) = x_bar(idir, :, :)
    adb_tmp(:, :) = (0.0d0, 0.0d0)
    call zpotrs_b(uplo, n, nrhs, a, adb_tmp, lda, b, b_wrk, ldb, info)
    if (info /= 0) stop 1
    adb_ref(idir, :, :) = adb_tmp(:, :)
    err_a = 0.0d0
    err_b = 0.0d0
    do j = 1, n
      do i = 1, n
        err_a = max(err_a, abs(adb_bv(idir, i, j) - adb_ref(idir, i, j)))
      end do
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
    do j = 1, n
      do i = j, n
        if (i == j) then
          call dlarnv(1, iseed, 1, rr)
          a_dir(i, j) = cmplx((rr(1) * 2.0e0 - 1.0e0) * 0.1e0, 0.0d0, 8)
        else
          call dlarnv(1, iseed, 1, rr); call dlarnv(1, iseed, 1, ri)
          a_dir(i, j) = cmplx((rr(1) * 2.0e0 - 1.0e0) * 0.1e0, (ri(1) * 2.0e0 - 1.0e0) * 0.1e0, 8)
        end if
      end do
    end do
    do j = 1, n
      do i = 1, j - 1
        a_dir(i, j) = conjg(a_dir(j, i))
      end do
    end do
    do j = 1, nrhs
      do i = 1, n
        call dlarnv(1, iseed, 1, rr); call dlarnv(1, iseed, 1, ri)
        b_dir(i, j) = cmplx(rr(1) * 2.0e0 - 1.0e0, ri(1) * 2.0e0 - 1.0e0, 8)
      end do
    end do
    bdb(idir, :, :) = x_bar(idir, :, :)
    adb_tmp(:, :) = (0.0d0, 0.0d0)
    b_wrk(:, :) = bdb(idir, :, :)
    call zpotrs_b(uplo, n, nrhs, a, adb_tmp, lda, b, b_wrk, ldb, info)
    if (info /= 0) stop 0
    adb_ref(idir, :, :) = adb_tmp(:, :)
    bdb(idir, :, :) = b_wrk(:, :)
    vjp_ad = 0.0d0
    do j = 1, n
      do i = 1, n
        vjp_ad = vjp_ad + dble(dble(conjg(adb_ref(idir, i, j)) * a_dir(i, j)))
      end do
    end do
    do j = 1, nrhs
      do i = 1, n
        vjp_ad = vjp_ad + dble(dble(conjg(bdb(idir, i, j)) * b_dir(i, j)))
      end do
    end do
    a_plus = a_orig + h * a_dir
    b_plus = b_orig + h * b_dir
    call zposv(uplo, n, nrhs, a_plus, lda, b_plus, ldb, info_fd)
    if (info_fd /= 0) stop 0
    j_plus = 0.0d0
    do j = 1, nrhs
      do i = 1, n
        j_plus = j_plus + dble(dble(conjg(b_plus(i, j)) * x_bar(idir, i, j)))
      end do
    end do
    a_minus = a_orig - h * a_dir
    b_minus = b_orig - h * b_dir
    call zposv(uplo, n, nrhs, a_minus, lda, b_minus, ldb, info_fd)
    if (info_fd /= 0) stop 0
    j_minus = 0.0d0
    do j = 1, nrhs
      do i = 1, n
        j_minus = j_minus + dble(dble(conjg(b_minus(i, j)) * x_bar(idir, i, j)))
      end do
    end do
    vjp_fd = (j_plus - j_minus) / (2.0d0 * h)
    abs_error = abs(vjp_fd - vjp_ad)
    abs_reference = max(abs(vjp_ad), abs(vjp_fd), 1.0d-12)
    relative_error = abs_error / abs_reference
    max_err_fd = max(max_err_fd, relative_error)
  end do
  if (max_err_fd > fail_tol) suite_ok = .false.


  write (*, '(1x,a,es12.4)') 'Max |BV - scalar| err: ', max_err_ab
  write (*, '(1x,a,es12.4)') 'Max rel err (VJP vs FD): ', max_err_fd

  if (.not. suite_ok) stop 1
end program test_zpotrs_bv
