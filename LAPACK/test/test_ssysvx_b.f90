! Reverse test for SSYSVX_B.
program test_ssysvx_b
  use lapack_linear_test_helpers, only: lapack_strict_check_ssysvx
  implicit none

  integer, parameter :: n = 5, nrhs = 2, lda = n, ldaf = n, ldx = n, ldb = n
  integer, parameter :: lwork = max(1, 100 * n)
  real, parameter :: h = 1.0e-4
  character(len=1), parameter :: fact = 'N'
  character(len=1) :: uplo
  character(len=1) :: uplo_values(2)
  integer :: uplo_idx

  integer, parameter :: strict_mat_max_try = 128
  integer :: strict_try, info, info_fd, i, j
  integer :: ipiv(n), iwork(n), iseed(4)
  logical :: strict_ok
  real :: rval(1), vjp_ad, vjp_fd, j_p, j_m, rel_err
  real :: a(lda, n), af(ldaf, n), b(ldb, nrhs), x(ldx, nrhs)
  real :: adb(lda, n), bdb(ldb, nrhs), x_bar(ldb, nrhs)
  real :: a_orig(lda, n), b_orig(ldb, nrhs)
  real :: a_dir(lda, n), b_dir(ldb, nrhs)
  real :: a_p(lda, n), a_m(lda, n), b_p(ldb, nrhs), b_m(ldb, nrhs)
  real :: work(lwork), ferr(nrhs), berr(nrhs), rcond
  real :: af_w(ldaf, n), x_fd(ldx, nrhs)

  external :: ssysvx, ssysvx_b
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

    ! Make a_orig fully symmetric (fill both triangles)
    do j = 1, n
      do i = j + 1, n
        a_orig(j, i) = a_orig(i, j)
      end do
    end do

    strict_ok = .false.
    do strict_try = 1, strict_mat_max_try
      iseed = (/3070, MOD(108+(42 + strict_try - 1)*7, 4096), MOD(3304+(42 + strict_try - 1)*13, 4096), 2*MOD(377+(42 + strict_try - 1)*19, 2048)+1/)
      do j = 1, n
        do i = j + 1, n
          call slarnv(1, iseed, 1, rval)
          a_orig(i, j) = (rval(1) * 2.0e0 - 1.0e0) * 0.25e0
        end do
        if (mod(j, 2) == 0) then
          a_orig(j, j) = -2.5e0 * real(n)
        else
          a_orig(j, j) = 2.5e0 * real(n)
        end if
      end do
      do j = 1, nrhs
        do i = 1, n
          call slarnv(1, iseed, 1, rval)
          b_orig(i, j) = rval(1) * 2.0e0 - 1.0e0
        end do
      end do
      do j = 1, n
        do i = 1, j
          call slarnv(1, iseed, 1, rval)
          a_dir(i, j) = rval(1) * 2.0e0 - 1.0e0
        end do
      end do
      do j = 1, n
        do i = j + 1, n
          a_dir(i, j) = a_dir(j, i)
        end do
      end do
      do j = 1, nrhs
        do i = 1, n
          call slarnv(1, iseed, 1, rval)
          b_dir(i, j) = rval(1) * 2.0e0 - 1.0e0
        end do
      end do
      do j = 1, nrhs
        do i = 1, n
          call slarnv(1, iseed, 1, rval)
          x_bar(i, j) = rval(1) * 2.0e0 - 1.0e0
        end do
      end do
      strict_ok = lapack_strict_check_ssysvx(uplo, n, a_orig, lda)
      if (strict_ok) exit
    end do
    if (.not. strict_ok) stop 1

    a = a_orig
    af = 0.0e0
    b = b_orig
    call ssysvx(fact, uplo, n, nrhs, a, lda, af, ldaf, ipiv, b, ldb, x, ldx, rcond, ferr, berr, work, lwork, iwork, info)
    if (info /= 0) stop 0

    bdb = x_bar
    call ssysvx_b(uplo, n, nrhs, af, adb, ldaf, ipiv, x, bdb, ldx, ldb, info)
    if (info /= 0) stop 0

    vjp_ad = 0.0e0
    do j = 1, n
      do i = 1, n
        vjp_ad = vjp_ad + adb(i, j) * a_dir(i, j)
      end do
    end do
    do j = 1, nrhs
      do i = 1, n
        vjp_ad = vjp_ad + bdb(i, j) * b_dir(i, j)
      end do
    end do

    a_p = a_orig + h * a_dir
    b_p = b_orig + h * b_dir
    af_w = 0.0e0
    call ssysvx(fact, uplo, n, nrhs, a_p, lda, af_w, ldaf, ipiv, b_p, ldb, x_fd, ldx, rcond, ferr, berr, work, lwork, iwork, &
        info_fd)
    if (info_fd /= 0) stop 0
    j_p = 0.0e0
    do j = 1, nrhs
      do i = 1, n
        j_p = j_p + x_fd(i, j) * x_bar(i, j)
      end do
    end do

    a_m = a_orig - h * a_dir
    b_m = b_orig - h * b_dir
    af_w = 0.0e0
    call ssysvx(fact, uplo, n, nrhs, a_m, lda, af_w, ldaf, ipiv, b_m, ldb, x_fd, ldx, rcond, ferr, berr, work, lwork, iwork, &
        info_fd)
    if (info_fd /= 0) stop 0
    j_m = 0.0e0
    do j = 1, nrhs
      do i = 1, n
        j_m = j_m + x_fd(i, j) * x_bar(i, j)
      end do
    end do

    vjp_fd = (j_p - j_m) / (2.0e0 * h)
    rel_err = abs(vjp_fd - vjp_ad) / max(abs(vjp_ad), abs(vjp_fd), 1.0e-12)
    write (*, '(1x,a,es12.4)') 'Rel err VJP: ', rel_err
    if (rel_err > 5.0e-2) stop 1
    write (*, '(1x,a)') 'PASS.'
  end do  ! uplo loop

end program test_ssysvx_b
