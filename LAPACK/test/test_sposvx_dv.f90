! Vector forward for SPOSVX_DV.
program test_sposvx_dv
  use lapack_linear_test_helpers, only: lapack_strict_check_sposvx
  implicit none

  integer, parameter :: n = 5, nrhs = 2, lda = n, ldaf = n, ldx = n, ldb = n, ndir = 2
  real, parameter :: h = 1.0e-3
  character(len=1), parameter :: fact = 'N'
  character(len=1) :: uplo
  character(len=1) :: uplo_values(2)
  integer :: uplo_idx

  integer, parameter :: strict_mat_max_try = 128
  integer :: strict_try, info, info_fd, i, j, idir
  integer :: iwork(n), iseed(4)
  logical :: strict_ok
  real :: rval(1), max_err, rel_err, central_diff
  real :: a(lda, n), af(ldaf, n), ad(ndir, lda, n), b(ldb, nrhs), x(ldx, nrhs), bd(ndir, ldb, nrhs)
  real :: a_orig(lda, n), b_orig(ldb, nrhs), ad_orig(ndir, lda, n), bd_orig(ndir, ldb, nrhs)
  real :: s(n), work(3 * n), ferr(nrhs), berr(nrhs), rcond
  character(len=1) :: equed
  real :: a_p(lda, n), a_m(lda, n), b_p(ldb, nrhs), b_m(ldb, nrhs)
  real :: af_w(ldaf, n), x_p(ldx, nrhs), x_m(ldx, nrhs)

  external :: sposvx, sposvx_dv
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
      iseed = (/643, MOD(1301+(42 + strict_try - 1)*7, 4096), MOD(3807+(42 + strict_try - 1)*13, 4096), 2*MOD(893+(42 + strict_try - 1)*19, 2048)+1/)
      do j = 1, n
        do i = 1, j
          call slarnv(1, iseed, 1, rval)
          a_orig(i, j) = (rval(1) * 2.0e0 - 1.0e0) * 0.3e0
        end do
      end do
      do j = 1, n
        do i = j + 1, n
          a_orig(i, j) = a_orig(j, i)
        end do
      end do
      do j = 1, n
        a_orig(j, j) = a_orig(j, j) + real(n)
      end do
      do idir = 1, ndir
        do j = 1, n
          do i = 1, j
            call slarnv(1, iseed, 1, rval)
            ad_orig(idir, i, j) = rval(1) * 2.0e0 - 1.0e0
          end do
        end do
        do j = 1, n
          do i = j + 1, n
            ad_orig(idir, i, j) = ad_orig(idir, j, i)
          end do
        end do
      end do
      do j = 1, nrhs
        do i = 1, n
          call slarnv(1, iseed, 1, rval)
          b_orig(i, j) = rval(1) * 2.0e0 - 1.0e0
        end do
      end do
      do idir = 1, ndir
        do j = 1, nrhs
          do i = 1, n
            call slarnv(1, iseed, 1, rval)
            bd_orig(idir, i, j) = rval(1) * 2.0e0 - 1.0e0
          end do
        end do
      end do
      strict_ok = lapack_strict_check_sposvx(n, a_orig, lda)
      if (strict_ok) exit
    end do
    if (.not. strict_ok) stop 1

    a = a_orig
    af = 0.0e0
    b = b_orig
    ad = ad_orig
    bd = bd_orig
    equed = 'N'
    call sposvx_dv(fact, uplo, n, nrhs, a, lda, ad, af, ldaf, equed, s, b, ldb, x, ldx, rcond, ferr, berr, work, iwork, bd, ndir, &
        info)
    if (info /= 0) stop 1

    max_err = 0.0e0
    do idir = 1, ndir
      do j = 1, nrhs
        do i = 1, n
          a_p = a_orig + h * ad_orig(idir, :, :)
          b_p = b_orig + h * bd_orig(idir, :, :)
          af_w = 0.0e0
          equed = 'N'
          call sposvx(fact, uplo, n, nrhs, a_p, lda, af_w, ldaf, equed, s, b_p, ldb, x_p, ldx, rcond, ferr, berr, work, iwork, &
              info_fd)
          if (info_fd /= 0) stop 0
          a_m = a_orig - h * ad_orig(idir, :, :)
          b_m = b_orig - h * bd_orig(idir, :, :)
          af_w = 0.0e0
          equed = 'N'
          call sposvx(fact, uplo, n, nrhs, a_m, lda, af_w, ldaf, equed, s, b_m, ldb, x_m, ldx, rcond, ferr, berr, work, iwork, &
              info_fd)
          if (info_fd /= 0) stop 0
          central_diff = (x_p(i, j) - x_m(i, j)) / (2.0e0 * h)
          if (abs(bd(idir, i, j)) > 1.0e-10) then
            rel_err = abs(central_diff - bd(idir, i, j)) / abs(bd(idir, i, j))
          else
            rel_err = abs(central_diff - bd(idir, i, j))
          end if
          max_err = max(max_err, rel_err)
          if (rel_err > 5.0e-2) stop 1
        end do
      end do
    end do
    write (*, '(1x,a,es12.4)') 'Max rel err: ', max_err
    write (*, '(1x,a)') 'PASS.'
  end do  ! uplo loop

end program test_sposvx_dv
