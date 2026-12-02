! Vector reverse: CGETRI_BV vs per-direction CGETRI_B and vs FD.
program test_cgetri_bv
  use lapack_linear_test_helpers, only: lapack_strict_check_cgetri
  implicit none

  integer, parameter :: n = 5, lda = n, ndir = 3
  integer, parameter :: lwork = max(10 * n, n * n)
  real, parameter :: h = 1.0e-3
  real, parameter :: fail_tol = 5.0e-3

  integer, parameter :: strict_mat_max_try = 128
  integer :: strict_try
  logical :: strict_ok

  external :: cgetrf, cgetri, cgetri_b, cgetri_bv
  interface
    subroutine slarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      real, intent(out) :: x(*)
    end subroutine
  end interface

  integer :: info, info_fd, i, j, idir
  integer :: ipiv(n), ipiv_fd(n), iseed(4)
  real :: rr(1), ri(1)
  complex :: a(lda, n), a_orig(lda, n)
  complex :: adb_bv(ndir, lda, n), adb_ref(ndir, lda, n)
  complex :: adb_tmp(lda, n)
  complex :: y_bar(ndir, lda, n)
  complex :: a_dir(lda, n)
  complex :: a_plus(lda, n), a_minus(lda, n)
  complex :: work(lwork)
  real :: vjp_ad, vjp_fd, j_plus, j_minus
  real :: abs_error, abs_reference, relative_error
  real :: err_a, max_err_ab, max_err_fd
  logical :: suite_ok

  write (*, '(1x,a)') '========================================'
  write (*, '(1x,a)') 'Testing CGETRI_BV (vector reverse)'
  write (*, '(1x,a)') '========================================'

  strict_ok = .false.
  do strict_try = 1, strict_mat_max_try
    iseed = (/3337, MOD(2246+(42 + strict_try - 1)*7, 4096), MOD(3234+(42 + strict_try - 1)*13, 4096), 2*MOD(1452+(42 + strict_try - 1)*19, 2048)+1/)

    do j = 1, n
      do i = 1, n
        call slarnv(1, iseed, 1, rr)
        call slarnv(1, iseed, 1, ri)
        a_orig(i, j) = cmplx((rr(1) * 2.0e0 - 1.0e0) * 0.3e0, (ri(1) * 2.0e0 - 1.0e0) * 0.3e0, 4)
      end do
      a_orig(j, j) = a_orig(j, j) + cmplx(real(n), 0.0e0, 4)
    end do

    do idir = 1, ndir
      do j = 1, n
        do i = 1, n
          call slarnv(1, iseed, 1, rr)
          call slarnv(1, iseed, 1, ri)
          y_bar(idir, i, j) = cmplx(rr(1) * 2.0e0 - 1.0e0, ri(1) * 2.0e0 - 1.0e0, 4)
        end do
      end do
    end do

    do j = 1, n
      do i = 1, n
        call slarnv(1, iseed, 1, rr)
        call slarnv(1, iseed, 1, ri)
        a_dir(i, j) = cmplx(rr(1) * 2.0e0 - 1.0e0, ri(1) * 2.0e0 - 1.0e0, 4)
      end do
    end do

    strict_ok = lapack_strict_check_cgetri(n, a_orig, lda)
    if (strict_ok) exit
  end do
  if (.not. strict_ok) then
    write (*, *) 'FAIL: strict matrix check (CGETRI) exhausted tries'
    stop 1
  end if

  a = a_orig
  call cgetrf(n, n, a, lda, ipiv, info)
  if (info /= 0) stop 0
  call cgetri(n, a, lda, ipiv, work, lwork, info)
  if (info /= 0) stop 0

  suite_ok = .true.

  adb_bv = y_bar
  call cgetri_bv(n, a, adb_bv, lda, info, ndir)
  if (info /= 0) stop 0

  do idir = 1, ndir
    adb_ref(idir, :, :) = y_bar(idir, :, :)
    adb_tmp(:, :) = adb_ref(idir, :, :)
    call cgetri_b(n, a, adb_tmp, lda, info)
    adb_ref(idir, :, :) = adb_tmp(:, :)
    if (info /= 0) stop 0
  end do

  max_err_ab = 0.0e0
  do idir = 1, ndir
    do j = 1, n
      do i = 1, n
        err_a = abs(adb_bv(idir, i, j) - adb_ref(idir, i, j))
        max_err_ab = max(max_err_ab, err_a)
      end do
    end do
  end do
  if (max_err_ab > 1.0e-5) then
    write (*, *) 'FAIL: BV vs B mismatch ', max_err_ab
    stop 1
  end if

  max_err_fd = 0.0e0
  do idir = 1, ndir
    vjp_ad = sum(real(real(conjg(adb_bv(idir, :, :)) * a_dir)))

    a_plus = a_orig + h * a_dir
    call cgetrf(n, n, a_plus, lda, ipiv_fd, info_fd)
    if (info_fd /= 0) stop 0
    call cgetri(n, a_plus, lda, ipiv_fd, work, lwork, info_fd)
    if (info_fd /= 0) stop 0
    j_plus = sum(real(real(conjg(a_plus) * y_bar(idir, :, :))))

    a_minus = a_orig - h * a_dir
    call cgetrf(n, n, a_minus, lda, ipiv_fd, info_fd)
    if (info_fd /= 0) stop 0
    call cgetri(n, a_minus, lda, ipiv_fd, work, lwork, info_fd)
    if (info_fd /= 0) stop 0
    j_minus = sum(real(real(conjg(a_minus) * y_bar(idir, :, :))))

    vjp_fd = (j_plus - j_minus) / (2.0e0 * h)
    abs_error = abs(vjp_fd - vjp_ad)
    abs_reference = max(abs(vjp_ad), abs(vjp_fd), 1.0e-12)
    relative_error = abs_error / abs_reference
    max_err_fd = max(max_err_fd, relative_error)
    if (relative_error > fail_tol) suite_ok = .false.
  end do

  write (*, '(1x,a,es12.4)') 'Max rel error BV vs FD: ', max_err_fd
  if (.not. suite_ok) stop 1
  write (*, '(1x,a)') 'PASS.'
end program test_cgetri_bv
