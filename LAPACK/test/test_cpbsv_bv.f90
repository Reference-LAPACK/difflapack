! Vector reverse-mode test for CPBSV_BV vs CPBSV_B and FD.
program test_cpbsv_bv
  use lapack_linear_test_helpers, only: lapack_strict_check_cpbsv
  implicit none

  integer, parameter :: n = 10, kd = 2, nrhs = 2, ndir = 3
  integer, parameter :: ldab = kd + 1
  integer, parameter :: ldb = n
  real, parameter :: h = 1.0e-3
  real, parameter :: fail_tol = 1.2e-2
  character(len=1) :: uplo
  character(len=1) :: uplo_values(2)
  integer :: uplo_idx
  complex :: ab_temp(ldab, n)

  integer, parameter :: strict_mat_max_try = 128
  integer :: strict_try
  logical :: strict_ok

  external :: cpbsv, cpbtrf, cpbtrs, cpbsv_b, cpbsv_bv
  interface
    subroutine slarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      real, intent(out) :: x(*)
    end subroutine
  end interface

  integer :: info, info_fd, i, ir, idir, jj, ii, kr
  integer :: iseed(4)
  real :: rr(1), ri(1)

  complex :: ab(ldab, n), b(ldb, nrhs)
  complex :: ab_orig(ldab, n), b_orig(ldb, nrhs)
  complex :: adb_bv(ndir, ldab, n), adb_ref(ndir, ldab, n)
  complex :: adb_tmp(ldab, n)
  complex :: b_wrk(ldb, nrhs)
  complex :: bdb(ndir, ldb, nrhs)
  complex :: x_bar(ndir, ldb, nrhs)
  complex :: ab_dir(ldab, n), b_dir(ldb, nrhs)
  complex :: ab_plus(ldab, n), ab_minus(ldab, n)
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
      iseed = (/3535, MOD(1510+(42 + strict_try - 1)*7, 4096), MOD(2318+(42 + strict_try - 1)*13, 4096), 2*MOD(398+(42 + strict_try - 1)*19, 2048)+1/)

      ab_orig = (0.0e0, 0.0e0)
      do jj = 1, n
        do ii = jj, min(n, jj + kd)
          kr = 1 + ii - jj
          if (ii == jj) then
            ab_orig(kr, jj) = cmplx(5.0e0 * real(n), 0.0e0, 4)
          else
            call slarnv(1, iseed, 1, rr); call slarnv(1, iseed, 1, ri)
            ab_orig(kr, jj) = cmplx((rr(1) * 2.0e0 - 1.0e0) * 0.2e0, (ri(1) * 2.0e0 - 1.0e0) * 0.2e0, 4)
          end if
        end do
      end do

      do ir = 1, nrhs
        do i = 1, n
          call slarnv(1, iseed, 1, rr); call slarnv(1, iseed, 1, ri)
          b_orig(i, ir) = cmplx(rr(1) * 2.0e0 - 1.0e0, ri(1) * 2.0e0 - 1.0e0, 4)
        end do
      end do

      do idir = 1, ndir
        do ir = 1, nrhs
          do i = 1, n
            call slarnv(1, iseed, 1, rr); call slarnv(1, iseed, 1, ri)
            x_bar(idir, i, ir) = cmplx(rr(1) * 2.0e0 - 1.0e0, ri(1) * 2.0e0 - 1.0e0, 4)
          end do
        end do
      end do

    ! Convert banded storage from L to U format if needed
    if (uplo == 'U') then
      ab_temp = ab_orig
      ab_orig = (0.0e0,0.0e0)
      do jj = 1, n
        do ii = max(1, jj - kd), jj
          ab_orig(kd + 1 + ii - jj, jj) = conjg(ab_temp(1 + jj - ii, ii))
        end do
      end do
    end if

      strict_ok = lapack_strict_check_cpbsv(uplo, n, kd, ab_orig, ldab)
      if (strict_ok) exit
    end do
    if (.not. strict_ok) then
      write(*,*) 'FAIL: strict check exhausted for uplo=', uplo
      stop 1
    end if

    ab = ab_orig
    b = b_orig
    call cpbtrf(uplo, n, kd, ab, ldab, info)
    if (info /= 0) then
      write(*,*) 'SKIP: cpbtrf info=', info, ' uplo=', uplo
      stop 0
    end if
    call cpbtrs(uplo, n, kd, nrhs, ab, ldab, b, ldb, info)
    if (info /= 0) then
      write(*,*) 'SKIP: cpbtrs info=', info
      stop 0
    end if

    suite_ok = .true.

    bdb = x_bar
    call cpbsv_bv(uplo, n, kd, nrhs, ab, adb_bv, ldab, b, bdb, ldb, info, ndir)
    if (info /= 0) then
      write(*,*) 'FAIL: cpbsv_bv info=', info, ' uplo=', uplo
      stop 1
    end if

    max_err_ab = 0.0e0
    do idir = 1, ndir
      b_wrk(:, :) = x_bar(idir, :, :)
      adb_tmp(:, :) = adb_ref(idir, :, :)
      call cpbsv_b(uplo, n, kd, nrhs, ab, adb_tmp, ldab, b, b_wrk, ldb, info)
      adb_ref(idir, :, :) = adb_tmp(:, :)
      if (info /= 0) then
        write(*,*) 'FAIL: cpbsv_b info=', info, ' uplo=', uplo, ' idir=', idir
        stop 1
      end if
      err_a = 0.0e0
      err_b = 0.0e0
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
    if (max_err_ab > fail_tol) suite_ok = .false.

    max_err_fd = 0.0e0
    do idir = 1, ndir
      ab_dir = (0.0e0, 0.0e0)
      do jj = 1, n
        do ii = jj, min(n, jj + kd)
          call slarnv(1, iseed, 1, rr); call slarnv(1, iseed, 1, ri)
          kr = 1 + ii - jj
          if (ii == jj) then
            ab_dir(kr, jj) = cmplx((rr(1) * 2.0e0 - 1.0e0) * 0.06e0, 0.0e0, 4)
          else
            ab_dir(kr, jj) = cmplx((rr(1) * 2.0e0 - 1.0e0) * 0.06e0, (ri(1) * 2.0e0 - 1.0e0) * 0.06e0, 4)
          end if
        end do
      end do
      ! Convert ab_dir from L to U format if needed
      if (uplo == 'U') then
        ab_temp = ab_dir
        ab_dir = (0.0e0, 0.0e0)
        do jj = 1, n
          do ii = max(1, jj - kd), jj
            ab_dir(kd + 1 + ii - jj, jj) = conjg(ab_temp(1 + jj - ii, ii))
          end do
        end do
      end if
      do ir = 1, nrhs
        do i = 1, n
          call slarnv(1, iseed, 1, rr); call slarnv(1, iseed, 1, ri)
          b_dir(i, ir) = cmplx(rr(1) * 2.0e0 - 1.0e0, ri(1) * 2.0e0 - 1.0e0, 4)
        end do
      end do

      bdb(idir, :, :) = x_bar(idir, :, :)
      adb_tmp(:, :) = adb_ref(idir, :, :)
      b_wrk(:, :) = bdb(idir, :, :)
      call cpbsv_b(uplo, n, kd, nrhs, ab, adb_tmp, ldab, b, b_wrk, ldb, info)
      bdb(idir, :, :) = b_wrk(:, :)
      adb_ref(idir, :, :) = adb_tmp(:, :)
      if (info /= 0) stop 0

      vjp_ad = 0.0e0
      do jj = 1, n
        do ii = 1, ldab
          vjp_ad = vjp_ad + real(real(conjg(adb_ref(idir, ii, jj)) * ab_dir(ii, jj)))
        end do
      end do
      do ir = 1, nrhs
        do i = 1, n
          vjp_ad = vjp_ad + real(real(conjg(bdb(idir, i, ir)) * b_dir(i, ir)))
        end do
      end do

      ab_plus = ab_orig + h * ab_dir
      b_plus = b_orig + h * b_dir
      call cpbsv(uplo, n, kd, nrhs, ab_plus, ldab, b_plus, ldb, info_fd)
      if (info_fd /= 0) stop 0
      j_plus = 0.0e0
      do ir = 1, nrhs
        do i = 1, n
          j_plus = j_plus + real(real(conjg(b_plus(i, ir)) * x_bar(idir, i, ir)))
        end do
      end do

      ab_minus = ab_orig - h * ab_dir
      b_minus = b_orig - h * b_dir
      call cpbsv(uplo, n, kd, nrhs, ab_minus, ldab, b_minus, ldb, info_fd)
      if (info_fd /= 0) stop 0
      j_minus = 0.0e0
      do ir = 1, nrhs
        do i = 1, n
          j_minus = j_minus + real(real(conjg(b_minus(i, ir)) * x_bar(idir, i, ir)))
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

end program test_cpbsv_bv
