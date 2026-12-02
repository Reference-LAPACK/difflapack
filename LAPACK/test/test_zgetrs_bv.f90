! Vector reverse: ZGETRS_BV vs ZGETRS_B and FD (TRANS N, C, and T).
program test_zgetrs_bv
  use lapack_linear_test_helpers, only: lapack_strict_check_zgesv
  implicit none
  integer, parameter :: n = 5, nrhs = 2, lda = n, ldb = n, ndir = 3
  double precision, parameter :: h = 1.0d-6
  double precision, parameter :: fail_tol = 8.0d-2
  integer, parameter :: strict_mat_max_try = 128
  integer :: strict_try, info, info_fd, i, j, idir, itrans
  character(len=1) :: trans
  logical :: strict_ok, suite_ok
  integer :: ipiv(n), ipiv_fd(n), iseed(4)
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
  external :: zgetrf, zgetrs, zgetrs_b, zgetrs_bv
  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
    end subroutine
  end interface

  strict_ok = .false.
  do strict_try = 1, strict_mat_max_try
    iseed = (/2616, MOD(1359+(42 + strict_try - 1)*7, 4096), MOD(462+(42 + strict_try - 1)*13, 4096), 2*MOD(1034+(42 + strict_try - 1)*19, 2048)+1/)
    do j = 1, n
      do i = 1, n
        call dlarnv(1, iseed, 1, rr); call dlarnv(1, iseed, 1, ri)
        a_orig(i, j) = cmplx((rr(1) * 2.0e0 - 1.0e0) * 0.3e0, (ri(1) * 2.0e0 - 1.0e0) * 0.3e0, 8)
      end do
      a_orig(j, j) = a_orig(j, j) + cmplx(dble(n), 0.0d0, 8)
    end do
    do j = 1, nrhs
      do i = 1, n
        call dlarnv(1, iseed, 1, rr); call dlarnv(1, iseed, 1, ri)
        b_orig(i, j) = cmplx(rr(1) * 2.0e0 - 1.0e0, ri(1) * 2.0e0 - 1.0e0, 8)
      end do
    end do
    ! Match RNG draws with test_zgetrs (ad_orig, bd_orig) before strict check.
    do j = 1, n
      do i = 1, n
        call dlarnv(1, iseed, 1, rr); call dlarnv(1, iseed, 1, ri)
      end do
    end do
    do j = 1, nrhs
      do i = 1, n
        call dlarnv(1, iseed, 1, rr); call dlarnv(1, iseed, 1, ri)
      end do
    end do
    strict_ok = lapack_strict_check_zgesv(n, a_orig, lda)
    if (strict_ok) exit
  end do
  if (.not. strict_ok) stop 1

  do idir = 1, ndir
    do j = 1, nrhs
      do i = 1, n
        call dlarnv(1, iseed, 1, rr); call dlarnv(1, iseed, 1, ri)
        x_bar(idir, i, j) = cmplx(rr(1) * 2.0e0 - 1.0e0, ri(1) * 2.0e0 - 1.0e0, 8)
      end do
    end do
  end do

  a = a_orig
  call zgetrf(n, n, a, lda, ipiv, info)
  if (info /= 0) stop 0

  suite_ok = .true.
  do itrans = 1, 3
    if (itrans == 1) then
      trans = 'N'
    else if (itrans == 2) then
      trans = 'C'
    else
      trans = 'T'
    end if
    b = b_orig
    call zgetrs(trans, n, nrhs, a, lda, ipiv, b, ldb, info)
    if (info /= 0) stop 1
    bdb = x_bar
    call zgetrs_bv(trans, n, nrhs, a, adb_bv, lda, ipiv, b, bdb, ldb, info, ndir)
    if (info /= 0) stop 1
    max_err_ab = 0.0d0
    do idir = 1, ndir
      b_wrk(:, :) = x_bar(idir, :, :)
      adb_tmp(:, :) = (0.0d0, 0.0d0)
      call zgetrs_b(trans, n, nrhs, a, adb_tmp, lda, ipiv, b, b_wrk, ldb, info)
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
        do i = 1, n
          call dlarnv(1, iseed, 1, rr); call dlarnv(1, iseed, 1, ri)
          a_dir(i, j) = cmplx(rr(1) * 2.0e0 - 1.0e0, ri(1) * 2.0e0 - 1.0e0, 8)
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
      call zgetrs_b(trans, n, nrhs, a, adb_tmp, lda, ipiv, b, b_wrk, ldb, info)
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
      call zgetrf(n, n, a_plus, lda, ipiv_fd, info_fd)
      if (info_fd /= 0) stop 0
      call zgetrs(trans, n, nrhs, a_plus, lda, ipiv_fd, b_plus, ldb, info_fd)
      if (info_fd /= 0) stop 0
      j_plus = 0.0d0
      do j = 1, nrhs
        do i = 1, n
          j_plus = j_plus + dble(dble(conjg(b_plus(i, j)) * x_bar(idir, i, j)))
        end do
      end do
      a_minus = a_orig - h * a_dir
      b_minus = b_orig - h * b_dir
      call zgetrf(n, n, a_minus, lda, ipiv_fd, info_fd)
      if (info_fd /= 0) stop 0
      call zgetrs(trans, n, nrhs, a_minus, lda, ipiv_fd, b_minus, ldb, info_fd)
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
  end do

  write (*, '(1x,a,es12.4)') 'Max |BV - scalar| err: ', max_err_ab
  write (*, '(1x,a,es12.4)') 'Max rel err (VJP vs FD): ', max_err_fd

  if (.not. suite_ok) stop 1
end program test_zgetrs_bv
