! Vector reverse-mode test for CGESV_BV: batch adjoint vs per-direction CGESV_B and vs FD.
program test_cgesv_bv
  use lapack_linear_test_helpers, only: lapack_strict_check_cgesv
  implicit none

  integer, parameter :: n = 5, nrhs = 2, lda = n, ldb = n, ndir = 3
  real, parameter :: h = 1.0e-3
  real, parameter :: fail_tol = 5.0e-2

  integer, parameter :: strict_mat_max_try = 128
  integer :: strict_try
  logical :: strict_ok

  external :: cgesv, cgesv_b, cgesv_bv
  interface
    subroutine slarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      real, intent(out) :: x(*)
    end subroutine
  end interface

  integer :: info, info_fd, i, j, idir
  integer :: ipiv(n), iseed(4)
  real :: rr(1), ri(1)

  complex :: a(lda, n), b(ldb, nrhs)
  complex :: a_orig(lda, n), b_orig(ldb, nrhs)
  complex :: adb_bv(ndir, lda, n), bdb(ndir, ldb, nrhs)
  complex :: adb_ref(ndir, lda, n)
  complex :: adb_tmp(lda, n)
  complex :: b_wrk(ldb, nrhs)
  complex :: x_bar(ndir, ldb, nrhs)

  complex :: a_dir(lda, n), b_dir(ldb, nrhs)
  complex :: a_plus(lda, n), a_minus(lda, n)
  complex :: b_plus(ldb, nrhs), b_minus(ldb, nrhs)

  real :: vjp_ad, vjp_fd, j_plus, j_minus
  real :: abs_error, abs_reference, relative_error
  real :: err_a, err_b, max_err_ab, max_err_fd
  logical :: suite_ok

  strict_ok = .false.
  do strict_try = 1, strict_mat_max_try
    iseed = (/2239, MOD(2049+(42 + strict_try - 1)*7, 4096), MOD(1138+(42 + strict_try - 1)*13, 4096), 2*MOD(1597+(42 + strict_try - 1)*19, 2048)+1/)

    do j = 1, n
      do i = 1, n
        call slarnv(1, iseed, 1, rr); call slarnv(1, iseed, 1, ri)
        a_orig(i, j) = cmplx((rr(1) * 2.0e0 - 1.0e0) * 0.3e0, (ri(1) * 2.0e0 - 1.0e0) * 0.3e0, 4)
      end do
      a_orig(j, j) = a_orig(j, j) + cmplx(real(n), 0.0e0, 4)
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

    strict_ok = lapack_strict_check_cgesv(n, a_orig, lda)
    if (strict_ok) exit
  end do
  if (.not. strict_ok) stop 1

  a = a_orig
  b = b_orig
  call cgesv(n, nrhs, a, lda, ipiv, b, ldb, info)
  if (info /= 0) stop 0

  suite_ok = .true.

  ! --- BV vs independent CGESV_B per direction ---
  bdb = x_bar
  call cgesv_bv(n, nrhs, a, adb_bv, lda, ipiv, b, bdb, ldb, info, ndir)
  if (info /= 0) stop 1

  max_err_ab = 0.0e0
  do idir = 1, ndir
    b_wrk(:, :) = x_bar(idir, :, :)
    adb_tmp(:, :) = adb_ref(idir, :, :)
    call cgesv_b(n, nrhs, a, adb_tmp, lda, ipiv, b, b_wrk, ldb, info)
    adb_ref(idir, :, :) = adb_tmp(:, :)
    if (info /= 0) stop 1
    err_a = 0.0e0
    err_b = 0.0e0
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

  ! --- FD vs scalar-B VJP for each direction ---
  max_err_fd = 0.0e0
  do idir = 1, ndir
    do j = 1, n
      do i = 1, n
        call slarnv(1, iseed, 1, rr); call slarnv(1, iseed, 1, ri)
        a_dir(i, j) = cmplx(rr(1) * 2.0e0 - 1.0e0, ri(1) * 2.0e0 - 1.0e0, 4)
      end do
    end do
    do j = 1, nrhs
      do i = 1, n
        call slarnv(1, iseed, 1, rr); call slarnv(1, iseed, 1, ri)
        b_dir(i, j) = cmplx(rr(1) * 2.0e0 - 1.0e0, ri(1) * 2.0e0 - 1.0e0, 4)
      end do
    end do

    bdb(idir, :, :) = x_bar(idir, :, :)
    adb_tmp(:, :) = adb_ref(idir, :, :)
    b_wrk(:, :) = bdb(idir, :, :)
    call cgesv_b(n, nrhs, a, adb_tmp, lda, ipiv, b, b_wrk, ldb, info)
    bdb(idir, :, :) = b_wrk(:, :)
    adb_ref(idir, :, :) = adb_tmp(:, :)
    if (info /= 0) stop 0

    vjp_ad = 0.0e0
    do j = 1, n
      do i = 1, n
        vjp_ad = vjp_ad + real(real(conjg(adb_ref(idir, i, j)) * a_dir(i, j)))
      end do
    end do
    do j = 1, nrhs
      do i = 1, n
        vjp_ad = vjp_ad + real(real(conjg(bdb(idir, i, j)) * b_dir(i, j)))
      end do
    end do

    a_plus = a_orig + h * a_dir
    b_plus = b_orig + h * b_dir
    call cgesv(n, nrhs, a_plus, lda, ipiv, b_plus, ldb, info_fd)
    if (info_fd /= 0) stop 0
    j_plus = 0.0e0
    do j = 1, nrhs
      do i = 1, n
        j_plus = j_plus + real(real(conjg(b_plus(i, j)) * x_bar(idir, i, j)))
      end do
    end do

    a_minus = a_orig - h * a_dir
    b_minus = b_orig - h * b_dir
    call cgesv(n, nrhs, a_minus, lda, ipiv, b_minus, ldb, info_fd)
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


  write (*, '(1x,a,es12.4)') 'Max |BV - scalar| err: ', max_err_ab
  write (*, '(1x,a,es12.4)') 'Max rel err (VJP vs FD): ', max_err_fd

  if (.not. suite_ok) stop 1
end program test_cgesv_bv

