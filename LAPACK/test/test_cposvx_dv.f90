! Vector forward for CPOSVX_DV.
program test_cposvx_dv
  use lapack_linear_test_helpers, only: lapack_strict_check_cposvx
  implicit none

  integer, parameter :: n = 5, nrhs = 2, lda = n, ldaf = n, ldx = n, ldb = n, ndir = 2
  real, parameter :: h = 1.0e-3
  character(len=1), parameter :: fact = 'N'
  character(len=1) :: uplo
  character(len=1) :: uplo_values(2)
  integer :: uplo_idx

  integer, parameter :: strict_mat_max_try = 128
  integer :: strict_try, info, info_fd, i, j, idir
  integer :: iseed(4)
  logical :: strict_ok
  real :: rr(1), ri(1), max_err, rel_err
  complex :: a(lda, n), af(ldaf, n), ad(ndir, lda, n), b(ldb, nrhs), x(ldx, nrhs), bd(ndir, ldb, nrhs)
  complex :: a_orig(lda, n), b_orig(ldb, nrhs), ad_orig(ndir, lda, n), bd_orig(ndir, ldb, nrhs)
  real :: s(n), rwork(2 * n), ferr(nrhs), berr(nrhs), rcond
  complex :: work(3 * n)
  character(len=1) :: equed
  complex :: a_p(lda, n), a_m(lda, n), b_p(ldb, nrhs), b_m(ldb, nrhs)
  complex :: af_w(ldaf, n), x_p(ldx, nrhs), x_m(ldx, nrhs)
  complex :: central_diff

  external :: cposvx, cposvx_dv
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

    strict_ok = .false.
    do strict_try = 1, strict_mat_max_try
      iseed = (/2503, MOD(1203+(42 + strict_try - 1)*7, 4096), MOD(123+(42 + strict_try - 1)*13, 4096), 2*MOD(1994+(42 + strict_try - 1)*19, 2048)+1/)
      do j = 1, n
        do i = 1, j
          if (i == j) then
            call slarnv(1, iseed, 1, rr)
            a_orig(i, j) = cmplx(real(n) + rr(1), 0.0e0, 4)
          else
            call slarnv(1, iseed, 1, rr); call slarnv(1, iseed, 1, ri)
            a_orig(i, j) = cmplx((rr(1) * 2.0e0 - 1.0e0) * 0.3e0, (ri(1) * 2.0e0 - 1.0e0) * 0.3e0, 4)
          end if
        end do
      end do
      do j = 1, n
        do i = j + 1, n
          a_orig(i, j) = conjg(a_orig(j, i))
        end do
      end do
      do idir = 1, ndir
        do j = 1, n
          do i = 1, j
            if (i == j) then
              call slarnv(1, iseed, 1, rr)
              ad_orig(idir, i, j) = cmplx((rr(1) * 2.0e0 - 1.0e0) * 0.1e0, 0.0e0, 4)
            else
              call slarnv(1, iseed, 1, rr); call slarnv(1, iseed, 1, ri)
              ad_orig(idir, i, j) = cmplx((rr(1) * 2.0e0 - 1.0e0) * 0.1e0, (ri(1) * 2.0e0 - 1.0e0) * 0.1e0, 4)
            end if
          end do
        end do
        do j = 1, n
          do i = j + 1, n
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
      strict_ok = lapack_strict_check_cposvx(n, a_orig, lda)
      if (strict_ok) exit
    end do
    if (.not. strict_ok) stop 1

    a = a_orig
    af = (0.0e0, 0.0e0)
    b = b_orig
    ad = ad_orig
    bd = bd_orig
    equed = 'N'
    call cposvx_dv(fact, uplo, n, nrhs, a, ad, lda, af, ldaf, equed, s, b, ldb, x, ldx, rcond, ferr, berr, work, rwork, bd, &
        ndir, info)
    if (info /= 0) stop 1

    max_err = 0.0e0
    do idir = 1, ndir
      do j = 1, nrhs
        do i = 1, n
          a_p = a_orig + h * ad_orig(idir, :, :)
          b_p = b_orig + h * bd_orig(idir, :, :)
          af_w = (0.0e0, 0.0e0)
          equed = 'N'
          call cposvx(fact, uplo, n, nrhs, a_p, lda, af_w, ldaf, equed, s, b_p, ldb, x_p, ldx, rcond, ferr, berr, work, rwork, &
              info_fd)
          if (info_fd /= 0) stop 0
          a_m = a_orig - h * ad_orig(idir, :, :)
          b_m = b_orig - h * bd_orig(idir, :, :)
          af_w = (0.0e0, 0.0e0)
          equed = 'N'
          call cposvx(fact, uplo, n, nrhs, a_m, lda, af_w, ldaf, equed, s, b_m, ldb, x_m, ldx, rcond, ferr, berr, work, rwork, &
              info_fd)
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
  end do  ! uplo loop

end program test_cposvx_dv
