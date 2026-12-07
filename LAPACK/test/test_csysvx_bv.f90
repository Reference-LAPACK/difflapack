! Vector reverse for CSYSVX_BV.
program test_csysvx_bv
  use lapack_linear_test_helpers, only: lapack_strict_check_csysvx
  implicit none

  integer, parameter :: n = 5, nrhs = 2, lda = n, ldaf = n, ldx = n, ldb = n, ndir = 3
  integer, parameter :: lwork = max(1, 100 * n)
  real, parameter :: h = 1.0e-3, fail_tol = 5.0e-2
  character(len=1), parameter :: fact = 'N'
  character(len=1) :: uplo
  character(len=1) :: uplo_values(2)
  integer :: uplo_idx

  integer, parameter :: strict_mat_max_try = 128
  integer :: strict_try, info, info_fd, i, j, idir
  integer :: ipiv(n), iseed(4)
  logical :: strict_ok, suite_ok
  real :: rr(1), ri(1), err_a, err_b, max_err_ab, max_err_fd
  real :: vjp_ad, vjp_fd, j_p, j_m, abs_error, abs_reference, relative_error
  real :: rwork(3 * n), ferr(nrhs), berr(nrhs), rcond
  complex :: work(lwork)
  complex :: a(lda, n), af(ldaf, n), b(ldb, nrhs), x(ldx, nrhs)
  complex :: a_orig(lda, n), b_orig(ldb, nrhs)
  complex :: adb_bv(ndir, ldaf, n), adb_ref(ldaf, n), bdb(ndir, ldb, nrhs), b_wrk(ldb, nrhs)
  complex :: x_bar(ndir, ldb, nrhs), a_dir(lda, n), b_dir(ldb, nrhs)
  complex :: a_p(lda, n), a_m(lda, n), b_p(ldb, nrhs), b_m(ldb, nrhs)
  complex :: af_w(ldaf, n), x_fd(ldx, nrhs)

  external :: csysvx, csysvx_b, csysvx_bv
  interface
    subroutine slarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      real, intent(out) :: x(*)
    end subroutine
  end interface

  uplo_values(1) = 'L'
  uplo_values(2) = 'U'

  do uplo_idx = 1, 2
    uplo = uplo_values(uplo_idx)

    suite_ok = .true.
    ! Make a_orig fully symmetric (fill both triangles)
    do j = 1, n
      do i = j + 1, n
        a_orig(j, i) = a_orig(i, j)
      end do
    end do

    strict_ok = .false.
    do strict_try = 1, strict_mat_max_try
      iseed = (/2388, MOD(3434+(42 + strict_try - 1)*7, 4096), MOD(1862+(42 + strict_try - 1)*13, 4096), 2*MOD(796+(42 + strict_try - 1)*19, 2048)+1/)
      do j = 1, n
        do i = j, n
          if (i == j) then
            if (mod(j, 2) == 0) then
              a_orig(i, j) = cmplx(-2.5e0 * real(n), 0.0e0, 4)
            else
              a_orig(i, j) = cmplx(2.5e0 * real(n), 0.0e0, 4)
            end if
          else
            call slarnv(1, iseed, 1, rr); call slarnv(1, iseed, 1, ri)
            a_orig(i, j) = cmplx((rr(1) * 2.0e0 - 1.0e0) * 0.25e0, (ri(1) * 2.0e0 - 1.0e0) * 0.25e0, 4)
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
      strict_ok = lapack_strict_check_csysvx(uplo, n, a_orig, lda)
      if (strict_ok) exit
    end do
    if (.not. strict_ok) stop 1

    a = a_orig
    af = (0.0e0, 0.0e0)
    b = b_orig
    call csysvx(fact, uplo, n, nrhs, a, lda, af, ldaf, ipiv, b, ldb, x, ldx, rcond, ferr, berr, work, lwork, rwork, info)
    if (info /= 0) stop 0

    bdb = x_bar
    call csysvx_bv(uplo, n, nrhs, af, adb_bv, ldaf, ipiv, x, bdb, ldx, ldb, info, ndir)
    if (info /= 0) stop 1

    max_err_ab = 0.0e0
    do idir = 1, ndir
      b_wrk(:, :) = x_bar(idir, :, :)
      call csysvx_b(uplo, n, nrhs, af, adb_ref, ldaf, ipiv, x, b_wrk, ldx, ldb, info)
      if (info /= 0) stop 1
      err_a = 0.0e0
      err_b = 0.0e0
      do j = 1, n
        do i = 1, n
          err_a = max(err_a, abs(adb_bv(idir, i, j) - adb_ref(i, j)))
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

    max_err_fd = 0.0e0
    do idir = 1, ndir
      do j = 1, n
        do i = j, n
          if (i == j) then
            call slarnv(1, iseed, 1, rr)
            a_dir(i, j) = cmplx((rr(1) * 2.0e0 - 1.0e0) * 0.08e0, 0.0e0, 4)
          else
            call slarnv(1, iseed, 1, rr); call slarnv(1, iseed, 1, ri)
            a_dir(i, j) = cmplx((rr(1) * 2.0e0 - 1.0e0) * 0.08e0, (ri(1) * 2.0e0 - 1.0e0) * 0.08e0, 4)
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
          call slarnv(1, iseed, 1, rr); call slarnv(1, iseed, 1, ri)
          b_dir(i, j) = cmplx(rr(1) * 2.0e0 - 1.0e0, ri(1) * 2.0e0 - 1.0e0, 4)
        end do
      end do

      b_wrk(:, :) = x_bar(idir, :, :)
      call csysvx_b(uplo, n, nrhs, af, adb_ref, ldaf, ipiv, x, b_wrk, ldx, ldb, info)
      if (info /= 0) stop 0
      bdb(idir, :, :) = b_wrk(:, :)

      vjp_ad = 0.0e0
      do j = 1, n
        do i = 1, n
          vjp_ad = vjp_ad + real(real(conjg(adb_ref(i, j)) * a_dir(i, j)))
        end do
      end do
      do j = 1, nrhs
        do i = 1, n
          vjp_ad = vjp_ad + real(real(conjg(bdb(idir, i, j)) * b_dir(i, j)))
        end do
      end do

      a_p = a_orig + h * a_dir
      b_p = b_orig + h * b_dir
      af_w = (0.0e0, 0.0e0)
      call csysvx(fact, uplo, n, nrhs, a_p, lda, af_w, ldaf, ipiv, b_p, ldb, x_fd, ldx, rcond, ferr, berr, work, lwork, rwork, &
          info_fd)
      if (info_fd /= 0) stop 0
      j_p = 0.0e0
      do j = 1, nrhs
        do i = 1, n
          j_p = j_p + real(real(conjg(x_fd(i, j)) * x_bar(idir, i, j)))
        end do
      end do
      a_m = a_orig - h * a_dir
      b_m = b_orig - h * b_dir
      af_w = (0.0e0, 0.0e0)
      call csysvx(fact, uplo, n, nrhs, a_m, lda, af_w, ldaf, ipiv, b_m, ldb, x_fd, ldx, rcond, ferr, berr, work, lwork, rwork, &
          info_fd)
      if (info_fd /= 0) stop 0
      j_m = 0.0e0
      do j = 1, nrhs
        do i = 1, n
          j_m = j_m + real(real(conjg(x_fd(i, j)) * x_bar(idir, i, j)))
        end do
      end do
      vjp_fd = (j_p - j_m) / (2.0e0 * h)
      abs_error = abs(vjp_fd - vjp_ad)
      abs_reference = max(abs(vjp_ad), abs(vjp_fd), 1.0e-12)
      relative_error = abs_error / abs_reference
      max_err_fd = max(max_err_fd, relative_error)
    end do
    if (max_err_fd > fail_tol) suite_ok = .false.

    if (.not. suite_ok) stop 1
    write (*, '(1x,a)') 'PASS.'
  end do  ! uplo loop


  write (*, '(1x,a,es12.4)') 'Max |BV - scalar| err: ', max_err_ab
  write (*, '(1x,a,es12.4)') 'Max rel err (VJP vs FD): ', max_err_fd

end program test_csysvx_bv
