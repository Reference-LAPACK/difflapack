! Vector reverse-mode test for ZSYSV_BV vs ZSYSV_B and FD.
program test_zsysv_bv
  use lapack_linear_test_helpers, only: lapack_strict_check_zsysv
  implicit none

  integer, parameter :: n = 5, nrhs = 2, lda = n, ldb = n, ndir = 3
  integer, parameter :: lwork = max(1, 100 * n)
  double precision, parameter :: h = 1.0d-6
  double precision, parameter :: fail_tol = 8.0d-2
  character(len=1) :: uplo
  character(len=1) :: uplo_values(2)
  integer :: uplo_idx

  integer, parameter :: strict_mat_max_try = 128
  integer :: strict_try
  logical :: strict_ok

  external :: zsysv, zsysv_b, zsysv_bv
  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
    end subroutine
  end interface

  integer :: info, info_fd, i, j, idir
  integer :: ipiv(n), iseed(4)
  double precision :: rr(1), ri(1)
  complex*16 :: work(lwork)

  complex*16 :: a(lda, n), b(ldb, nrhs)
  complex*16 :: a_orig(lda, n), b_orig(ldb, nrhs)
  complex*16 :: adb_bv(ndir, lda, n), adb_ref(ndir, lda, n)
  complex*16 :: adb_tmp(lda, n)
  complex*16 :: b_wrk(ldb, nrhs)
  complex*16 :: bdb(ndir, ldb, nrhs)
  complex*16 :: x_bar(ndir, ldb, nrhs)
  complex*16 :: a_dir(lda, n), b_dir(ldb, nrhs)
  complex*16 :: a_plus(lda, n), a_minus(lda, n)
  complex*16 :: b_plus(ldb, nrhs), b_minus(ldb, nrhs)

  double precision :: vjp_ad, vjp_fd, j_plus, j_minus
  double precision :: abs_error, abs_reference, relative_error
  double precision :: err_a, err_b, max_err_ab, max_err_fd
  logical :: suite_ok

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
      iseed = (/3401, MOD(3586+(42 + strict_try - 1)*7, 4096), MOD(2908+(42 + strict_try - 1)*13, 4096), 2*MOD(944+(42 + strict_try - 1)*19, 2048)+1/)

      do j = 1, n
        do i = j, n
          if (i == j) then
            if (mod(j, 2) == 0) then
              a_orig(i, j) = cmplx(-2.5d0 * dble(n), 0.0d0, 8)
            else
              a_orig(i, j) = cmplx(2.5d0 * dble(n), 0.0d0, 8)
            end if
          else
            call dlarnv(1, iseed, 1, rr); call dlarnv(1, iseed, 1, ri)
            a_orig(i, j) = cmplx((rr(1) * 2.0d0 - 1.0d0) * 0.25d0, (ri(1) * 2.0d0 - 1.0d0) * 0.25d0, 8)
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

      strict_ok = lapack_strict_check_zsysv(uplo, n, a_orig, lda)
      if (strict_ok) exit
    end do
    if (.not. strict_ok) stop 1

    a = a_orig
    b = b_orig
    call zsysv(uplo, n, nrhs, a, lda, ipiv, b, ldb, work, lwork, info)
    if (info /= 0) stop 0

    suite_ok = .true.

    bdb = x_bar
    call zsysv_bv(uplo, n, nrhs, a, adb_bv, lda, ipiv, b, bdb, ldb, info, ndir)
    if (info /= 0) stop 1

    max_err_ab = 0.0d0
    do idir = 1, ndir
      b_wrk(:, :) = x_bar(idir, :, :)
      adb_tmp(:, :) = adb_ref(idir, :, :)
      call zsysv_b(uplo, n, nrhs, a, adb_tmp, lda, ipiv, b, b_wrk, ldb, info)
      adb_ref(idir, :, :) = adb_tmp(:, :)
      if (info /= 0) stop 1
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
            a_dir(i, j) = cmplx((rr(1) * 2.0d0 - 1.0d0) * 0.08d0, 0.0d0, 8)
          else
            call dlarnv(1, iseed, 1, rr); call dlarnv(1, iseed, 1, ri)
            a_dir(i, j) = cmplx((rr(1) * 2.0d0 - 1.0d0) * 0.08d0, (ri(1) * 2.0d0 - 1.0d0) * 0.08d0, 8)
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
          call dlarnv(1, iseed, 1, rr); call dlarnv(1, iseed, 1, ri)
          b_dir(i, j) = cmplx(rr(1) * 2.0d0 - 1.0d0, ri(1) * 2.0d0 - 1.0d0, 8)
        end do
      end do

      b_wrk(:, :) = x_bar(idir, :, :)
      adb_tmp(:, :) = adb_ref(idir, :, :)
      call zsysv_b(uplo, n, nrhs, a, adb_tmp, lda, ipiv, b, b_wrk, ldb, info)
      adb_ref(idir, :, :) = adb_tmp(:, :)
      bdb(idir, :, :) = b_wrk(:, :)
      if (info /= 0) stop 0

      vjp_ad = 0.0d0
      do j = 1, n
        do i = 1, n
          vjp_ad = vjp_ad + dble(real(dconjg(adb_ref(idir, i, j)) * a_dir(i, j)))
        end do
      end do
      do j = 1, nrhs
        do i = 1, n
          vjp_ad = vjp_ad + dble(real(dconjg(bdb(idir, i, j)) * b_dir(i, j)))
        end do
      end do

      a_plus = a_orig + h * a_dir
      b_plus = b_orig + h * b_dir
      call zsysv(uplo, n, nrhs, a_plus, lda, ipiv, b_plus, ldb, work, lwork, info_fd)
      if (info_fd /= 0) stop 0
      j_plus = 0.0d0
      do j = 1, nrhs
        do i = 1, n
          j_plus = j_plus + dble(real(dconjg(b_plus(i, j)) * x_bar(idir, i, j)))
        end do
      end do

      a_minus = a_orig - h * a_dir
      b_minus = b_orig - h * b_dir
      call zsysv(uplo, n, nrhs, a_minus, lda, ipiv, b_minus, ldb, work, lwork, info_fd)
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

end program test_zsysv_bv
