! Vector reverse-mode test for DPBSV_BV vs DPBSV_B and FD.
program test_dpbsv_bv
  use lapack_linear_test_helpers, only: lapack_strict_check_dpbsv
  implicit none

  integer, parameter :: n = 10, kd = 2, nrhs = 2, ndir = 3
  integer, parameter :: ldab = kd + 1
  integer, parameter :: ldb = n
  double precision, parameter :: h = 1.0d-6
  ! fail_tol (BV parity + FD): see diff-lapack/docs/LINEAR_SOLVERS.md (Reverse-mode FD checks).
  double precision, parameter :: fail_tol = 2.5d-3

  character(len=1) :: uplo
  character(len=1) :: uplo_values(2)
  integer :: uplo_idx
  double precision :: ab_temp(ldab, n)

  integer, parameter :: strict_mat_max_try = 128
  integer :: strict_try
  logical :: strict_ok

  external :: dpbsv, dpbtrf, dpbtrs, dpbsv_b, dpbsv_bv
  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
    end subroutine
  end interface

  integer :: info, info_fd, i, ir, idir, jj, ii, kr
  integer :: iseed(4)
  double precision :: rval(1)

  double precision :: ab(ldab, n), b(ldb, nrhs)
  double precision :: ab_orig(ldab, n), b_orig(ldb, nrhs)
  double precision :: adb_bv(ndir, ldab, n), adb_ref(ndir, ldab, n)
  double precision :: adb_tmp(ldab, n)
  double precision :: b_wrk(ldb, nrhs)
  double precision :: bdb(ndir, ldb, nrhs)
  double precision :: x_bar(ndir, ldb, nrhs)

  double precision :: ab_dir(ldab, n), b_dir(ldb, nrhs)
  double precision :: ab_plus(ldab, n), ab_minus(ldab, n)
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
    write (*, '(1x,a)') 'Testing DPBSV_BV (vector reverse)'
    write (*, '(1x,a)') '========================================'

    strict_ok = .false.
    do strict_try = 1, strict_mat_max_try
      iseed = (/3450, MOD(2101+(42 + strict_try - 1)*7, 4096), MOD(3525+(42 + strict_try - 1)*13, 4096), 2*MOD(1968+(42 + strict_try - 1)*19, 2048)+1/)

      ab_orig = 0.0d0
      do jj = 1, n
        do ii = jj, min(n, jj + kd)
          kr = 1 + ii - jj
          if (ii == jj) then
            ab_orig(kr, jj) = 5.0d0 * dble(n)
          else
            call dlarnv(1, iseed, 1, rval)
            ab_orig(kr, jj) = (rval(1) * 2.0d0 - 1.0d0) * 0.2d0
          end if
        end do
      end do

      do ir = 1, nrhs
        do i = 1, n
          call dlarnv(1, iseed, 1, rval)
          b_orig(i, ir) = rval(1) * 2.0d0 - 1.0d0
        end do
      end do

      do idir = 1, ndir
        do ir = 1, nrhs
          do i = 1, n
            call dlarnv(1, iseed, 1, rval)
            x_bar(idir, i, ir) = rval(1) * 2.0d0 - 1.0d0
          end do
        end do
      end do

    ! Convert banded storage from L to U format if needed
    if (uplo == 'U') then
      ab_temp = ab_orig
      ab_orig = 0.0d0
      do jj = 1, n
        do ii = max(1, jj - kd), jj
          ab_orig(kd + 1 + ii - jj, jj) = ab_temp(1 + jj - ii, ii)
        end do
      end do
    end if

      strict_ok = lapack_strict_check_dpbsv(uplo, n, kd, ab_orig, ldab)
      if (strict_ok) exit
    end do
    if (.not. strict_ok) then
      write (*, *) 'FAIL: strict matrix check (DPBSV) exhausted tries'
      stop 1
    end if

    ab = ab_orig
    b = b_orig
    call dpbtrf(uplo, n, kd, ab, ldab, info)
    if (info /= 0) then
      write (*, *) 'SKIP: DPBTRF returned info = ', info
      stop 0
    end if
    call dpbtrs(uplo, n, kd, nrhs, ab, ldab, b, ldb, info)
    if (info /= 0) then
      write (*, *) 'SKIP: DPBTRS returned info = ', info
      stop 0
    end if

    suite_ok = .true.

    bdb = x_bar
    call dpbsv_bv(uplo, n, kd, nrhs, ab, adb_bv, ldab, b, bdb, ldb, info, ndir)
    if (info /= 0) then
      write (*, *) 'FAIL: DPBSV_BV returned info = ', info
      stop 1
    end if

    max_err_ab = 0.0d0
    do idir = 1, ndir
      b_wrk(:, :) = x_bar(idir, :, :)
      adb_tmp(:, :) = adb_ref(idir, :, :)
      call dpbsv_b(uplo, n, kd, nrhs, ab, adb_tmp, ldab, b, b_wrk, ldb, info)
      adb_ref(idir, :, :) = adb_tmp(:, :)
      if (info /= 0) then
        write (*, *) 'FAIL: DPBSV_B ref info = ', info
        stop 1
      end if
      err_a = 0.0d0
      err_b = 0.0d0
      do jj = 1, n
        do ii = jj, min(n, jj + kd)
          kr = 1 + ii - jj
          err_a = max(err_a, abs(adb_bv(idir, kr, jj) - adb_ref(idir, kr, jj)))
        end do
      end do
      do ir = 1, nrhs
        do i = 1, n
          err_b = max(err_b, abs(bdb(idir, i, ir) - b_wrk(i, ir)))
        end do
      end do
      max_err_ab = max(max_err_ab, err_a, err_b)
    end do

    write (*, '(1x,a,es12.4)') 'Max |BV - scalar B| (A_bar and B_bar): ', max_err_ab
    if (max_err_ab > fail_tol) then
      write (*, *) 'FAIL: DPBSV_BV does not match DPBSV_B per direction'
      suite_ok = .false.
    end if

    max_err_fd = 0.0d0
    do idir = 1, ndir
      ab_dir = 0.0d0
      do jj = 1, n
        do ii = jj, min(n, jj + kd)
          call dlarnv(1, iseed, 1, rval)
          kr = 1 + ii - jj
          ab_dir(kr, jj) = (rval(1) * 2.0d0 - 1.0d0) * 0.06d0
        end do
      end do
      ! Convert ab_dir from L to U format if needed
      if (uplo == 'U') then
        ab_temp = ab_dir
        ab_dir = 0.0d0
        do jj = 1, n
          do ii = max(1, jj - kd), jj
            ab_dir(kd + 1 + ii - jj, jj) = ab_temp(1 + jj - ii, ii)
          end do
        end do
      end if
      do ir = 1, nrhs
        do i = 1, n
          call dlarnv(1, iseed, 1, rval)
          b_dir(i, ir) = rval(1) * 2.0d0 - 1.0d0
        end do
      end do

      b_wrk(:, :) = x_bar(idir, :, :)
      adb_tmp(:, :) = adb_ref(idir, :, :)
      call dpbsv_b(uplo, n, kd, nrhs, ab, adb_tmp, ldab, b, b_wrk, ldb, info)
      adb_ref(idir, :, :) = adb_tmp(:, :)
      bdb(idir, :, :) = b_wrk(:, :)
      if (info /= 0) then
        write (*, *) 'SKIP: DPBSV_B for FD prep info = ', info
        stop 0
      end if

      vjp_ad = 0.0d0
      do jj = 1, n
        do ii = 1, ldab
          vjp_ad = vjp_ad + adb_ref(idir, ii, jj) * ab_dir(ii, jj)
        end do
      end do
      do ir = 1, nrhs
        do i = 1, n
          vjp_ad = vjp_ad + bdb(idir, i, ir) * b_dir(i, ir)
        end do
      end do

      ab_plus = ab_orig + h * ab_dir
      b_plus = b_orig + h * b_dir
      call dpbsv(uplo, n, kd, nrhs, ab_plus, ldab, b_plus, ldb, info_fd)
      if (info_fd /= 0) then
        write (*, *) 'SKIP: DPBSV (+h) info = ', info_fd
        stop 0
      end if
      j_plus = 0.0d0
      do ir = 1, nrhs
        do i = 1, n
          j_plus = j_plus + b_plus(i, ir) * x_bar(idir, i, ir)
        end do
      end do

      ab_minus = ab_orig - h * ab_dir
      b_minus = b_orig - h * b_dir
      call dpbsv(uplo, n, kd, nrhs, ab_minus, ldab, b_minus, ldb, info_fd)
      if (info_fd /= 0) then
        write (*, *) 'SKIP: DPBSV (-h) info = ', info_fd
        stop 0
      end if
      j_minus = 0.0d0
      do ir = 1, nrhs
        do i = 1, n
          j_minus = j_minus + b_minus(i, ir) * x_bar(idir, i, ir)
        end do
      end do

      vjp_fd = (j_plus - j_minus) / (2.0d0 * h)
      abs_error = abs(vjp_fd - vjp_ad)
      abs_reference = max(abs(vjp_ad), abs(vjp_fd), 1.0d-12)
      relative_error = abs_error / abs_reference
      max_err_fd = max(max_err_fd, relative_error)
    end do

    write (*, '(1x,a,es12.4)') 'Max relative error VJP vs FD (per idir): ', max_err_fd
    if (max_err_fd > fail_tol) then
      write (*, *) 'FAIL: VJP vs FD mismatch'
      suite_ok = .false.
    end if

    if (.not. suite_ok) then
      stop 1
    end if

    write (*, '(1x,a)') 'PASS: DPBSV_BV matches DPBSV_B and FD checks.'
  end do  ! uplo loop

end program test_dpbsv_bv
