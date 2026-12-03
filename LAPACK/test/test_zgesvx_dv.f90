! Vector forward test for ZGESVX_DV vs central FD; TRANS='N' and 'C'.
program test_zgesvx_dv
  use lapack_linear_test_helpers, only: lapack_strict_check_zgesvx
  implicit none

  integer, parameter :: n = 5, nrhs = 2, lda = n, ldaf = n, ldx = n, ldb = n, ndir = 2
  double precision, parameter :: h = 1.0d-6
  character(len=1), parameter :: fact = 'N'
  character(len=1) :: trans
  character(len=1) :: trans_values(2)
  integer :: trans_idx

  integer, parameter :: strict_mat_max_try = 128
  integer :: strict_try
  logical :: strict_ok

  integer :: info, info_fd, i, j, idir
  integer :: ipiv(n), iseed(4)
  double precision :: rwork(2 * n)
  double precision :: rr(1), ri(1)
  double complex :: a(lda, n), af(ldaf, n), b(ldb, nrhs), x(ldx, nrhs)
  double complex :: ad(ndir, lda, n), bd(ndir, ldb, nrhs)
  double complex :: a_orig(lda, n), b_orig(ldb, nrhs), ad_orig(ndir, lda, n), bd_orig(ndir, ldb, nrhs)
  double complex :: work(2 * n)
  double precision :: r(n), c(n), ferr(nrhs), berr(nrhs), rcond
  character(len=1) :: equed
  double complex :: a_plus(lda, n), a_minus(lda, n), b_plus(ldb, nrhs), b_minus(ldb, nrhs)
  double complex :: af_w(ldaf, n), x_plus(ldx, nrhs), x_minus(ldx, nrhs)
  double complex :: central_diff
  double precision :: rel_err, max_err

  external :: zgesvx, zgesvx_dv
  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
    end subroutine
  end interface

  write (*, '(1x,a)') '========================================'
  write (*, '(1x,a)') 'Testing ZGESVX_DV'
  write (*, '(1x,a)') '========================================'

  strict_ok = .false.
  do strict_try = 1, strict_mat_max_try
    iseed = (/3302, MOD(1211+(42 + strict_try - 1)*7, 4096), MOD(2610+(42 + strict_try - 1)*13, 4096), 2*MOD(371+(42 + strict_try - 1)*19, 2048)+1/)
    do j = 1, n
      do i = 1, n
        call dlarnv(1, iseed, 1, rr)
        call dlarnv(1, iseed, 1, ri)
        a_orig(i, j) = dcmplx((rr(1) * 2.0d0 - 1.0d0) * 0.3d0, (ri(1) * 2.0d0 - 1.0d0) * 0.3d0)
      end do
      a_orig(j, j) = a_orig(j, j) + dcmplx(dble(n), 0.0d0)
    end do
    do j = 1, nrhs
      do i = 1, n
        call dlarnv(1, iseed, 1, rr)
        call dlarnv(1, iseed, 1, ri)
        b_orig(i, j) = dcmplx(rr(1) * 2.0d0 - 1.0d0, ri(1) * 2.0d0 - 1.0d0)
      end do
    end do
    do idir = 1, ndir
      do j = 1, n
        do i = 1, n
          call dlarnv(1, iseed, 1, rr)
          call dlarnv(1, iseed, 1, ri)
          ad_orig(idir, i, j) = dcmplx(rr(1) * 2.0d0 - 1.0d0, ri(1) * 2.0d0 - 1.0d0)
        end do
      end do
      do j = 1, nrhs
        do i = 1, n
          call dlarnv(1, iseed, 1, rr)
          call dlarnv(1, iseed, 1, ri)
          bd_orig(idir, i, j) = dcmplx(rr(1) * 2.0d0 - 1.0d0, ri(1) * 2.0d0 - 1.0d0)
        end do
      end do
    end do
    strict_ok = lapack_strict_check_zgesvx(n, a_orig, lda)
    if (strict_ok) exit
  end do
  if (.not. strict_ok) then
    write (*, *) 'FAIL: strict check exhausted tries'
    stop 1
  end if

  trans_values(1) = 'N'
  trans_values(2) = 'C'
  do trans_idx = 1, 2
    trans = trans_values(trans_idx)
    write (*, *) 'Case: TRANS=', trans

  a = a_orig
  af = (0.0d0, 0.0d0)
  b = b_orig
  ad = ad_orig
  bd = bd_orig
  equed = 'N'
  call zgesvx_dv(fact, trans, n, nrhs, a, ad, lda, af, ldaf, ipiv, equed, r, c, b, bd, ldb, x, ldx, rcond, ferr, berr,  &
        work, rwork, info, ndir)
  if (info /= 0) then
    write (*, *) 'ERROR: ZGESVX_DV info = ', info
    stop 1
  end if

  max_err = 0.0d0
  do idir = 1, ndir
    do j = 1, nrhs
      do i = 1, n
        a_plus = a_orig + h * ad_orig(idir, :, :)
        b_plus = b_orig + h * bd_orig(idir, :, :)
        af_w = (0.0d0, 0.0d0)
        equed = 'N'
        call zgesvx(fact, trans, n, nrhs, a_plus, lda, af_w, ldaf, ipiv, equed, r, c, b_plus, ldb, x_plus, ldx, rcond, ferr,  &
        berr, work, rwork, info_fd)
        if (info_fd /= 0) stop 0
        a_minus = a_orig - h * ad_orig(idir, :, :)
        b_minus = b_orig - h * bd_orig(idir, :, :)
        af_w = (0.0d0, 0.0d0)
        equed = 'N'
        call zgesvx(fact, trans, n, nrhs, a_minus, lda, af_w, ldaf, ipiv, equed, r, c, b_minus, ldb, x_minus, ldx, rcond,  &
        ferr, berr, work, rwork, info_fd)
        if (info_fd /= 0) stop 0
        central_diff = (x_plus(i, j) - x_minus(i, j)) / (2.0d0 * h)
        if (abs(bd(idir, i, j)) > 1.0d-10) then
          rel_err = abs(central_diff - bd(idir, i, j)) / abs(bd(idir, i, j))
        else
          rel_err = abs(central_diff - bd(idir, i, j))
        end if
        max_err = max(max_err, rel_err)
        if (rel_err > 5.0d-3) then
          write (*, *) 'FAIL idir,i,j,rel', idir, i, j, rel_err
          stop 1
        end if
      end do
    end do
  end do

  write (*, '(1x,a,es12.4)') 'Max relative error (dX): ', max_err
  end do
  write (*, '(1x,a)') 'All tests completed successfully.'
end program test_zgesvx_dv
