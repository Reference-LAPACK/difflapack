! Vector forward for ZSYSVX_DV.
program test_zsysvx_dv
  use lapack_linear_test_helpers, only: lapack_strict_check_zsysvx
  implicit none

  integer, parameter :: n = 5, nrhs = 2, lda = n, ldaf = n, ldx = n, ldb = n, ndir = 2
  integer, parameter :: lwork = max(1, 100 * n)
  double precision, parameter :: h = 1.0d-6
  character(len=1), parameter :: fact = 'N'
  character(len=1) :: uplo
  character(len=1) :: uplo_values(2)
  integer :: uplo_idx

  integer, parameter :: strict_mat_max_try = 128
  integer :: strict_try, info, info_fd, i, j, idir
  integer :: ipiv(n), iseed(4)
  logical :: strict_ok
  double precision :: rr(1), ri(1), max_err, rel_err
  double precision :: rwork(3 * n), ferr(nrhs), berr(nrhs), rcond
  complex*16 :: work(lwork)
  complex*16 :: a(lda, n), af(ldaf, n), ad(ndir, lda, n), b(ldb, nrhs), x(ldx, nrhs), bd(ndir, ldb, nrhs)
  complex*16 :: a_orig(lda, n), b_orig(ldb, nrhs), ad_orig(ndir, lda, n), bd_orig(ndir, ldb, nrhs)
  complex*16 :: a_p(lda, n), a_m(lda, n), b_p(ldb, nrhs), b_m(ldb, nrhs)
  complex*16 :: af_w(ldaf, n), x_p(ldx, nrhs), x_m(ldx, nrhs)
  complex*16 :: central_diff

  external :: zsysvx, zsysvx_dv
  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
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
      iseed = (/3171, MOD(1342+(42 + strict_try - 1)*7, 4096), MOD(513+(42 + strict_try - 1)*13, 4096), 2*MOD(90+(42 + strict_try - 1)*19, 2048)+1/)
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
      do idir = 1, ndir
        do j = 1, n
          do i = j, n
            if (i == j) then
              call dlarnv(1, iseed, 1, rr)
              ad_orig(idir, i, j) = cmplx((rr(1) * 2.0d0 - 1.0d0) * 0.08d0, 0.0d0, 8)
            else
              call dlarnv(1, iseed, 1, rr); call dlarnv(1, iseed, 1, ri)
              ad_orig(idir, i, j) = cmplx((rr(1) * 2.0d0 - 1.0d0) * 0.08d0, (ri(1) * 2.0d0 - 1.0d0) * 0.08d0, 8)
            end if
          end do
        end do
        do j = 1, n
          do i = 1, j - 1
            ad_orig(idir, i, j) = ad_orig(idir, j, i)
          end do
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
            bd_orig(idir, i, j) = cmplx(rr(1) * 2.0d0 - 1.0d0, ri(1) * 2.0d0 - 1.0d0, 8)
          end do
        end do
      end do
      strict_ok = lapack_strict_check_zsysvx(uplo, n, a_orig, lda)
      if (strict_ok) exit
    end do
    if (.not. strict_ok) stop 1

    a = a_orig
    af = (0.0d0, 0.0d0)
    b = b_orig
    ad = ad_orig
    bd = bd_orig
    call zsysvx_dv(fact, uplo, n, nrhs, a, lda, ad, af, ldaf, ipiv, b, ldb, x, ldx, rcond, ferr, berr, rwork, bd, ndir, info)
    if (info /= 0) stop 1

    max_err = 0.0d0
    do idir = 1, ndir
      do j = 1, nrhs
        do i = 1, n
          a_p = a_orig + h * ad_orig(idir, :, :)
          b_p = b_orig + h * bd_orig(idir, :, :)
          af_w = (0.0d0, 0.0d0)
          call zsysvx(fact, uplo, n, nrhs, a_p, lda, af_w, ldaf, ipiv, b_p, ldb, x_p, ldx, rcond, ferr, berr, work, lwork, &
              rwork, info_fd)
          if (info_fd /= 0) stop 0
          a_m = a_orig - h * ad_orig(idir, :, :)
          b_m = b_orig - h * bd_orig(idir, :, :)
          af_w = (0.0d0, 0.0d0)
          call zsysvx(fact, uplo, n, nrhs, a_m, lda, af_w, ldaf, ipiv, b_m, ldb, x_m, ldx, rcond, ferr, berr, work, lwork, &
              rwork, info_fd)
          if (info_fd /= 0) stop 0
          central_diff = (x_p(i, j) - x_m(i, j)) / (2.0d0 * h)
          if (abs(bd(idir, i, j)) > 1.0d-10) then
            rel_err = abs(central_diff - bd(idir, i, j)) / abs(bd(idir, i, j))
          else
            rel_err = abs(central_diff - bd(idir, i, j))
          end if
          max_err = max(max_err, rel_err)
          if (rel_err > 5.0d-3) stop 1
        end do
      end do
    end do
    write (*, '(1x,a,es12.4)') 'Max rel err: ', max_err
    write (*, '(1x,a)') 'PASS.'
  end do  ! uplo loop

end program test_zsysvx_dv
