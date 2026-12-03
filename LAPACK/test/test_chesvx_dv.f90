! Vector forward for CHESVX_DV.
program test_chesvx_dv
  use lapack_linear_test_helpers, only: lapack_strict_check_chesvx
  implicit none

  integer, parameter :: n = 5, nrhs = 2, lda = n, ldaf = n, ldx = n, ldb = n, ndir = 2
  integer, parameter :: lwork = max(1, 100 * n)
  real, parameter :: h = 1.0e-4
  character(len=1), parameter :: fact = 'N', uplo = 'L'

  integer, parameter :: strict_mat_max_try = 128
  integer :: strict_try, info, info_fd, i, j, idir
  integer :: ipiv(n), iseed(4)
  logical :: strict_ok
  real :: rr(1), ri(1), max_err, rel_err
  real :: rwork(3 * n), ferr(nrhs), berr(nrhs), rcond
  complex :: work(lwork)
  complex :: a(lda, n), af(ldaf, n), ad(ndir, lda, n), b(ldb, nrhs), x(ldx, nrhs), bd(ndir, ldb, nrhs)
  complex :: a_orig(lda, n), b_orig(ldb, nrhs), ad_orig(ndir, lda, n), bd_orig(ndir, ldb, nrhs)
  complex :: a_p(lda, n), a_m(lda, n), b_p(ldb, nrhs), b_m(ldb, nrhs)
  complex :: af_w(ldaf, n), x_p(ldx, nrhs), x_m(ldx, nrhs)
  complex :: central_diff
  complex :: bd_chk(ldb, nrhs)

  external :: chesvx, chesvx_dv, chesvx_d
  interface
    subroutine slarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      real, intent(out) :: x(*)
    end subroutine
  end interface

  strict_ok = .false.
  do strict_try = 1, strict_mat_max_try
    iseed = (/2365, MOD(842+(42 + strict_try - 1)*7, 4096), MOD(1664+(42 + strict_try - 1)*13, 4096), 2*MOD(636+(42 + strict_try - 1)*19, 2048)+1/)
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
        a_orig(i, j) = conjg(a_orig(j, i))
      end do
    end do
    do idir = 1, ndir
      do j = 1, n
        do i = j, n
          if (i == j) then
            call slarnv(1, iseed, 1, rr)
            ad_orig(idir, i, j) = cmplx((rr(1) * 2.0e0 - 1.0e0) * 0.08e0, 0.0e0, 4)
          else
            call slarnv(1, iseed, 1, rr); call slarnv(1, iseed, 1, ri)
            ad_orig(idir, i, j) = cmplx((rr(1) * 2.0e0 - 1.0e0) * 0.08e0, (ri(1) * 2.0e0 - 1.0e0) * 0.08e0, 4)
          end if
        end do
      end do
      do j = 1, n
        do i = 1, j - 1
          ad_orig(idir, i, j) = conjg(ad_orig(idir, j, i))
        end do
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
          bd_orig(idir, i, j) = cmplx(rr(1) * 2.0e0 - 1.0e0, ri(1) * 2.0e0 - 1.0e0, 4)
        end do
      end do
    end do
    strict_ok = lapack_strict_check_chesvx(uplo, n, a_orig, lda)
    if (strict_ok) exit
  end do
  if (.not. strict_ok) stop 1

  a = a_orig
  af = (0.0e0, 0.0e0)
  b = b_orig
  ad = ad_orig
  bd = bd_orig
  call chesvx_dv(fact, uplo, n, nrhs, a, lda, ad, af, ldaf, ipiv, b, ldb, x, ldx, rcond, ferr, berr, rwork, bd, ndir, info)
  if (info /= 0) stop 1

  do idir = 1, ndir
    bd_chk = bd_orig(idir, :, :)
    call chesvx_d(uplo, n, nrhs, ad_orig(idir, 1, 1), lda, af, ldaf, ipiv, x, ldx, bd_chk, ldb, info)
    if (info /= 0) stop 1
    if (maxval(abs(bd_chk - bd(idir, :, :))) > 3.0e-3) stop 1
  end do

  max_err = 0.0e0
  do idir = 1, ndir
    do j = 1, nrhs
      do i = 1, n
        a_p = a_orig + h * ad_orig(idir, :, :)
        b_p = b_orig + h * bd_orig(idir, :, :)
        af_w = (0.0e0, 0.0e0)
        call chesvx(fact, uplo, n, nrhs, a_p, lda, af_w, ldaf, ipiv, b_p, ldb, x_p, ldx, rcond, ferr, berr, work, lwork, &
            rwork, info_fd)
        if (info_fd /= 0) stop 0
        a_m = a_orig - h * ad_orig(idir, :, :)
        b_m = b_orig - h * bd_orig(idir, :, :)
        af_w = (0.0e0, 0.0e0)
        call chesvx(fact, uplo, n, nrhs, a_m, lda, af_w, ldaf, ipiv, b_m, ldb, x_m, ldx, rcond, ferr, berr, work, lwork, &
            rwork, info_fd)
        if (info_fd /= 0) stop 0
        central_diff = (x_p(i, j) - x_m(i, j)) / (2.0e0 * h)
        if (abs(bd(idir, i, j)) > 1.0e-6) then
          rel_err = abs(central_diff - bd(idir, i, j)) / abs(bd(idir, i, j))
        else
          rel_err = abs(central_diff - bd(idir, i, j))
        end if
        max_err = max(max_err, rel_err)
        if (rel_err > 2.0e-1) stop 1
      end do
    end do
  end do
  write (*, '(1x,a,es12.4)') 'Max rel err: ', max_err
  write (*, '(1x,a)') 'PASS.'
end program test_chesvx_dv
