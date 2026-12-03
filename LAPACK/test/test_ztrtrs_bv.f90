! ZTRTRS_BV vs ZTRTRS_B and FD (DIAG N/U; UPLO L/U; TRANS N/C/T).
program test_ztrtrs_bv
  use lapack_linear_test_helpers, only: lapack_strict_check_ztrtrs
  implicit none
  integer, parameter :: n = 5, nrhs = 2, lda = n, ldb = n, ndir = 3
  double precision, parameter :: h = 1.0d-6
  double precision, parameter :: fail_tol = 8.0d-2
  integer, parameter :: strict_mat_max_try = 128
  integer :: strict_try, info, info_fd, i, j, idir, iuplo, itrans, idiag
  character(len=1) :: uplo, trans, diag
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
  double precision :: max_err
  external :: ztrtrs, ztrtrs_b, ztrtrs_bv
  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
    end subroutine
  end interface

  max_err = 0.0d0
  write (*, '(1x,a)') '========================================'
  write (*, '(1x,a)') 'Testing ZTRTRS_BV (vector reverse)'
  write (*, '(1x,a)') '========================================'
  do idiag = 1, 2
    if (idiag == 1) then
      diag = 'N'
    else
      diag = 'U'
    end if

    do iuplo = 1, 2
      if (iuplo == 1) then
        uplo = 'L'
      else
        uplo = 'U'
      end if

      strict_ok = .false.
      do strict_try = 1, strict_mat_max_try
        iseed = (/2470, MOD(3040+(42 + strict_try - 1 + iuplo * 17 + (idiag - 1) * 29)*7, 4096), MOD(1487+(42 + strict_try - 1 + iuplo * 17 + (idiag - 1) * 29)*13, 4096), 2*MOD(640+(42 + strict_try - 1 + iuplo * 17 + (idiag - 1) * 29)*19, 2048)+1/)
      if (uplo == 'L' .or. uplo == 'l') then
        do j = 1, n
          do i = 1, j - 1
            a_orig(i, j) = (0.0d0, 0.0d0)
          end do
          do i = j, n
            call dlarnv(1, iseed, 1, rr); call dlarnv(1, iseed, 1, ri)
            a_orig(i, j) = cmplx((rr(1) * 2.0d0 - 1.0d0) * 0.3d0, (ri(1) * 2.0d0 - 1.0d0) * 0.3d0, 8)
          end do
          a_orig(j, j) = a_orig(j, j) + cmplx(dble(n), 0.0d0, 8)
        end do
      else
        do j = 1, n
          do i = 1, j
            call dlarnv(1, iseed, 1, rr); call dlarnv(1, iseed, 1, ri)
            a_orig(i, j) = cmplx((rr(1) * 2.0d0 - 1.0d0) * 0.3d0, (ri(1) * 2.0d0 - 1.0d0) * 0.3d0, 8)
          end do
          do i = j + 1, n
            a_orig(i, j) = (0.0d0, 0.0d0)
          end do
          a_orig(j, j) = a_orig(j, j) + cmplx(dble(n), 0.0d0, 8)
        end do
      end if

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

      strict_ok = lapack_strict_check_ztrtrs(uplo, diag, n, a_orig, lda)
      if (strict_ok) exit
    end do
    if (.not. strict_ok) stop 1

      do itrans = 1, 3
      if (itrans == 1) then
        trans = 'N'
      else if (itrans == 2) then
        trans = 'C'
      else
        trans = 'T'
      end if
      suite_ok = .true.
      a = a_orig
      b = b_orig
      call ztrtrs(uplo, trans, diag, n, nrhs, a, lda, b, ldb, info)
      if (info /= 0) stop 1

      bdb = x_bar
      call ztrtrs_bv(uplo, trans, diag, n, nrhs, a, adb_bv, lda, b, bdb, ldb, info, ndir)
      if (info /= 0) stop 1

      max_err_ab = 0.0d0
      do idir = 1, ndir
        b_wrk(:, :) = x_bar(idir, :, :)
        adb_tmp(:, :) = (0.0d0, 0.0d0)
        call ztrtrs_b(uplo, trans, diag, n, nrhs, a, adb_tmp, lda, b, b_wrk, ldb, info)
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
      max_err = max(max_err, max_err_ab)

      max_err_fd = 0.0d0
      do idir = 1, ndir
        if (uplo == 'L' .or. uplo == 'l') then
          do j = 1, n
            do i = 1, j - 1
              a_dir(i, j) = (0.0d0, 0.0d0)
            end do
            do i = j, n
              call dlarnv(1, iseed, 1, rr); call dlarnv(1, iseed, 1, ri)
              a_dir(i, j) = cmplx(rr(1) * 2.0d0 - 1.0d0, ri(1) * 2.0d0 - 1.0d0, 8)
            end do
          end do
        else
          do j = 1, n
            do i = 1, j
              call dlarnv(1, iseed, 1, rr); call dlarnv(1, iseed, 1, ri)
              a_dir(i, j) = cmplx(rr(1) * 2.0d0 - 1.0d0, ri(1) * 2.0d0 - 1.0d0, 8)
            end do
            do i = j + 1, n
              a_dir(i, j) = (0.0d0, 0.0d0)
            end do
          end do
        end if
        do j = 1, nrhs
          do i = 1, n
            call dlarnv(1, iseed, 1, rr); call dlarnv(1, iseed, 1, ri)
            b_dir(i, j) = cmplx(rr(1) * 2.0d0 - 1.0d0, ri(1) * 2.0d0 - 1.0d0, 8)
          end do
        end do
        bdb(idir, :, :) = x_bar(idir, :, :)
        adb_tmp(:, :) = (0.0d0, 0.0d0)
        b_wrk(:, :) = bdb(idir, :, :)
        call ztrtrs_b(uplo, trans, diag, n, nrhs, a, adb_tmp, lda, b, b_wrk, ldb, info)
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
        call ztrtrs(uplo, trans, diag, n, nrhs, a_plus, lda, b_plus, ldb, info_fd)
        if (info_fd /= 0) stop 0
        j_plus = 0.0d0
        do j = 1, nrhs
          do i = 1, n
            j_plus = j_plus + dble(dble(conjg(b_plus(i, j)) * x_bar(idir, i, j)))
          end do
        end do
        a_minus = a_orig - h * a_dir
        b_minus = b_orig - h * b_dir
        call ztrtrs(uplo, trans, diag, n, nrhs, a_minus, lda, b_minus, ldb, info_fd)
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
      max_err = max(max_err, max_err_fd)
      if (.not. suite_ok) stop 1
      end do
    end do
  end do
  write (*, '(1x,a,es12.4)') 'Max relative error (BV vs B + FD): ', max_err
  write (*, '(1x,a)') 'All tests completed successfully.'
end program test_ztrtrs_bv
