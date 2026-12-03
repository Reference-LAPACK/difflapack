! Vector reverse: DGETRI_BV vs per-direction DGETRI_B and vs FD.
program test_dgetri_bv
  use lapack_linear_test_helpers, only: lapack_strict_check_dgetri
  implicit none

  integer, parameter :: n = 5, lda = n, ndir = 3
  integer, parameter :: lwork = max(10 * n, n * n)
  double precision, parameter :: h = 1.0d-6
  double precision, parameter :: fail_tol = 1.0d-3

  integer, parameter :: strict_mat_max_try = 128
  integer :: strict_try
  logical :: strict_ok

  external :: dgetrf, dgetri, dgetri_b, dgetri_bv, dgetrf_bv
  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
    end subroutine
  end interface

  integer :: info, info_fd, i, j, idir
  integer :: ipiv(n), ipiv_fd(n), iseed(4)
  double precision :: rval(1)
  double precision :: a(lda, n), a_orig(lda, n)
  double precision :: a_fac(lda, n), a_tmp(lda, n)
  ! Tapenade-style vector layout: leading dimension is direction
  double precision :: adb_bv(ndir, lda, n), adb_ref(ndir, lda, n)
  double precision :: y_bar(ndir, lda, n)
  double precision :: adb_tmp(lda, n)
  double precision :: a_dir(lda, n)
  double precision :: a_plus(lda, n), a_minus(lda, n)
  double precision :: work(lwork)
  double precision :: work_getrf(lda, n, 4, ndir)
  double precision :: vjp_ad, vjp_fd, j_plus, j_minus
  double precision :: abs_error, abs_reference, relative_error
  double precision :: err_a, max_err_ab, max_err_fd
  logical :: suite_ok

  write (*, '(1x,a)') '========================================'
  write (*, '(1x,a)') 'Testing DGETRI_BV (vector reverse)'
  write (*, '(1x,a)') '========================================'

  strict_ok = .false.
  do strict_try = 1, strict_mat_max_try
    iseed = (/1886, MOD(3568+(42 + strict_try - 1)*7, 4096), MOD(630+(42 + strict_try - 1)*13, 4096), 2*MOD(516+(42 + strict_try - 1)*19, 2048)+1/)

    do j = 1, n
      do i = 1, n
        call dlarnv(1, iseed, 1, rval)
        a_orig(i, j) = (rval(1) * 2.0d0 - 1.0d0) * 0.3d0
      end do
      a_orig(j, j) = a_orig(j, j) + dble(n)
    end do

    do idir = 1, ndir
      do j = 1, n
        do i = 1, n
          call dlarnv(1, iseed, 1, rval)
          y_bar(idir, i, j) = rval(1) * 2.0d0 - 1.0d0
        end do
      end do
    end do

    do j = 1, n
      do i = 1, n
        call dlarnv(1, iseed, 1, rval)
        a_dir(i, j) = rval(1) * 2.0d0 - 1.0d0
      end do
    end do

    strict_ok = lapack_strict_check_dgetri(n, a_orig, lda)
    if (strict_ok) exit
  end do
  if (.not. strict_ok) then
    write (*, *) 'FAIL: strict matrix check (DGETRI) exhausted tries'
    stop 1
  end if

  a = a_orig
  call dgetrf(n, n, a, lda, ipiv, info)
  if (info /= 0) stop 0
  a_fac = a

  suite_ok = .true.

  adb_bv = y_bar
  a_tmp = a_fac
  call dgetri_bv(n, a_tmp, adb_bv, lda, ipiv, work, lwork, info, ndir)
  if (info /= 0) stop 0

  call dgetrf_bv(n, n, a, adb_bv, lda, ipiv, info, ndir, work_getrf)
  if (info /= 0) stop 0

  do idir = 1, ndir
    adb_ref(idir, :, :) = y_bar(idir, :, :)
    a_tmp = a_fac
    adb_tmp(:, :) = adb_ref(idir, :, :)
    call dgetri_b(n, a_tmp, adb_tmp, lda, ipiv, work, lwork, info)
    if (info /= 0) stop 0
    adb_ref(idir, :, :) = adb_tmp(:, :)
  end do

  call dgetrf_bv(n, n, a, adb_ref, lda, ipiv, info, ndir, work_getrf)
  if (info /= 0) stop 0

  max_err_ab = 0.0d0
  do idir = 1, ndir
    do j = 1, n
      do i = 1, n
        err_a = abs(adb_bv(idir, i, j) - adb_ref(idir, i, j))
        max_err_ab = max(max_err_ab, err_a)
      end do
    end do
  end do
  if (max_err_ab > 1.0d-12) then
    write (*, *) 'FAIL: BV vs B mismatch ', max_err_ab
    stop 1
  end if

  max_err_fd = 0.0d0
  do idir = 1, ndir
    vjp_ad = sum(adb_bv(idir, :, :) * a_dir)

    a_plus = a_orig + h * a_dir
    call dgetrf(n, n, a_plus, lda, ipiv_fd, info_fd)
    if (info_fd /= 0) stop 0
    call dgetri(n, a_plus, lda, ipiv_fd, work, lwork, info_fd)
    if (info_fd /= 0) stop 0
    j_plus = sum(a_plus * y_bar(idir, :, :))

    a_minus = a_orig - h * a_dir
    call dgetrf(n, n, a_minus, lda, ipiv_fd, info_fd)
    if (info_fd /= 0) stop 0
    call dgetri(n, a_minus, lda, ipiv_fd, work, lwork, info_fd)
    if (info_fd /= 0) stop 0
    j_minus = sum(a_minus * y_bar(idir, :, :))

    vjp_fd = (j_plus - j_minus) / (2.0d0 * h)
    abs_error = abs(vjp_fd - vjp_ad)
    abs_reference = max(abs(vjp_ad), abs(vjp_fd), 1.0d-12)
    relative_error = abs_error / abs_reference
    max_err_fd = max(max_err_fd, relative_error)
    if (relative_error > fail_tol) suite_ok = .false.
  end do

  write (*, '(1x,a,es12.4)') 'Max rel error BV vs FD: ', max_err_fd
  if (.not. suite_ok) stop 1
  write (*, '(1x,a)') 'PASS.'
end program test_dgetri_bv
