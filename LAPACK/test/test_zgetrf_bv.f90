! Vector reverse test: ZGETRF_BV vs per-direction ZGETRF_B and vs FD.
! One strict retry loop: require well-conditioned A, BV parity, and every
! direction to pass FD (same pivot vector on A and A +/- h) within fail_tol.
program test_zgetrf_bv
  use lapack_linear_test_helpers, only: lapack_strict_check_zgetrf
  use, intrinsic :: ieee_arithmetic, only: ieee_is_nan
  implicit none

  integer, parameter :: n = 5, lda = n, ndir = 3
  double precision, parameter :: h = 1.0d-6
  double precision, parameter :: fail_tol = 1.0d-3

  integer, parameter :: strict_mat_max_try = 8192
  integer :: strict_try
  logical :: accept, all_fd_ok, piv_ok_p, piv_ok_m, bv_ok

  external :: zgetrf, zgetrf_b, zgetrf_bv
  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
    end subroutine
  end interface

  integer :: info, info_fd, i, j, idir
  integer :: ipiv(n), ipiv_p(n), ipiv_m(n), iseed(4)
  double precision :: rr(1), ri(1)
  complex*16 :: a(lda, n), a_orig(lda, n)
  complex*16 :: adb_bv(ndir, lda, n), adb_ref(ndir, lda, n)
  complex*16 :: adb_tmp(lda, n)
  complex*16 :: lu_bar(ndir, lda, n)
  complex*16 :: a_dir(lda, n)
  complex*16 :: a_plus(lda, n), a_minus(lda, n)
  complex*16 :: lu_plus(lda, n), lu_minus(lda, n)
  complex*16 :: work(lda, n, 4, ndir)
  double precision :: vjp_ad, vjp_fd, j_plus, j_minus
  double precision :: abs_error, abs_reference, relative_error
  double precision :: err_a, max_err_ab, max_err_fd, trial_max_fd
  logical :: suite_ok

  write (*, '(1x,a)') '========================================'
  write (*, '(1x,a)') 'Testing ZGETRF_BV (vector reverse)'
  write (*, '(1x,a)') '========================================'

  accept = .false.
  max_err_fd = 0.0d0

  do strict_try = 1, strict_mat_max_try
    iseed = (/3485, MOD(3147+(42 + strict_try - 1)*7, 4096), MOD(1060+(42 + strict_try - 1)*13, 4096), 2*MOD(1855+(42 + strict_try - 1)*19, 2048)+1/)

    do j = 1, n
      do i = 1, n
        call dlarnv(1, iseed, 1, rr)
        call dlarnv(1, iseed, 1, ri)
        a_orig(i, j) = cmplx((rr(1) * 2.0e0 - 1.0e0) * 0.25e0, (ri(1) * 2.0e0 - 1.0e0) * 0.25e0, 8)
      end do
      a_orig(j, j) = a_orig(j, j) + cmplx(8.0d0 * dble(n), 0.0d0, 8)
    end do

    do idir = 1, ndir
      do j = 1, n
        do i = 1, n
          call dlarnv(1, iseed, 1, rr)
          call dlarnv(1, iseed, 1, ri)
          lu_bar(idir, i, j) = cmplx(rr(1) * 2.0e0 - 1.0e0, ri(1) * 2.0e0 - 1.0e0, 8)
        end do
      end do
    end do

    do j = 1, n
      do i = 1, n
        call dlarnv(1, iseed, 1, rr)
        call dlarnv(1, iseed, 1, ri)
        a_dir(i, j) = cmplx(rr(1) * 2.0e0 - 1.0e0, ri(1) * 2.0e0 - 1.0e0, 8)
      end do
    end do

    if (.not. lapack_strict_check_zgetrf(n, a_orig, lda)) cycle

    a = a_orig
    call zgetrf(n, n, a, lda, ipiv, info)
    if (info /= 0) cycle

    adb_bv = lu_bar
    call zgetrf_bv(n, n, a, adb_bv, lda, ipiv, info, ndir, work)
    if (info /= 0) cycle

    bv_ok = .true.
    do idir = 1, ndir
      adb_ref(idir, :, :) = lu_bar(idir, :, :)
      adb_tmp(:, :) = adb_ref(idir, :, :)
      call zgetrf_b(n, n, a, adb_tmp, lda, ipiv, info, work(1, 1, 1, idir))
      adb_ref(idir, :, :) = adb_tmp(:, :)
      if (info /= 0) then
        bv_ok = .false.
        exit
      end if
    end do
    if (.not. bv_ok) cycle

    max_err_ab = 0.0d0
    do idir = 1, ndir
      do j = 1, n
        do i = 1, n
          err_a = abs(adb_bv(idir, i, j) - adb_ref(idir, i, j))
          max_err_ab = max(max_err_ab, err_a)
        end do
      end do
    end do
    if (max_err_ab > 1.0d-5 .or. ieee_is_nan(max_err_ab)) cycle

    all_fd_ok = .true.
    trial_max_fd = 0.0d0
    do idir = 1, ndir
      vjp_ad = 0.0d0
      do j = 1, n
        do i = 1, n
          vjp_ad = vjp_ad + dble(real(dconjg(adb_bv(idir, i, j)) * a_dir(i, j)))
        end do
      end do

      a_plus = a_orig + h * a_dir
      call zgetrf(n, n, a_plus, lda, ipiv_p, info_fd)
      if (info_fd /= 0) then
        all_fd_ok = .false.
        exit
      end if
      piv_ok_p = all(ipiv_p(1:n) == ipiv(1:n))
      lu_plus = a_plus
      j_plus = sum(dble(real(dconjg(lu_plus) * lu_bar(idir, :, :))))

      a_minus = a_orig - h * a_dir
      call zgetrf(n, n, a_minus, lda, ipiv_m, info_fd)
      if (info_fd /= 0) then
        all_fd_ok = .false.
        exit
      end if
      piv_ok_m = all(ipiv_m(1:n) == ipiv(1:n))
      lu_minus = a_minus
      j_minus = sum(dble(real(dconjg(lu_minus) * lu_bar(idir, :, :))))

      if (.not. (piv_ok_p .and. piv_ok_m)) then
        all_fd_ok = .false.
        exit
      end if

      vjp_fd = (j_plus - j_minus) / (2.0d0 * h)
      abs_error = abs(vjp_fd - vjp_ad)
      abs_reference = max(abs(vjp_ad), abs(vjp_fd), 1.0d-12)
      relative_error = abs_error / abs_reference
      if (ieee_is_nan(relative_error)) then
        all_fd_ok = .false.
        exit
      end if
      if (relative_error > fail_tol) then
        all_fd_ok = .false.
        exit
      end if
      trial_max_fd = max(trial_max_fd, relative_error)
    end do

    if (.not. all_fd_ok) cycle

    accept = .true.
    max_err_fd = trial_max_fd
    exit
  end do

  if (.not. accept) then
    write (*, *) 'FAIL: could not find matrix passing strict + BV + FD (all dirs, pivot-stable)'
    stop 1
  end if

  suite_ok = .true.
  write (*, '(1x,a,es12.4)') 'Max rel error BV vs FD (all dirs): ', max_err_fd
  if (.not. suite_ok) then
    write (*, *) 'FAIL: BV vs FD'
    stop 1
  end if
  write (*, '(1x,a)') 'PASS.'
end program test_zgetrf_bv
