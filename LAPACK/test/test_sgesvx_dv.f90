! Vector forward test for SGESVX_DV vs central FD; TRANS='N' and 'T'.
program test_sgesvx_dv
  use lapack_linear_test_helpers, only: lapack_strict_check_sgesvx
  implicit none

  integer, parameter :: n = 5, nrhs = 2, lda = n, ldaf = n, ldx = n, ldb = n, ndir = 2
  real, parameter :: h = 1.0e-3
  character(len=1), parameter :: fact = 'N'
  character(len=1) :: trans
  character(len=1) :: trans_values(2)
  integer :: trans_idx

  integer, parameter :: strict_mat_max_try = 128
  integer :: strict_try
  logical :: strict_ok

  integer :: info, info_fd, i, j, idir
  integer :: ipiv(n), iwork(n), iseed(4)
  real :: rval(1)
  real :: a(lda, n), af(ldaf, n), b(ldb, nrhs), x(ldx, nrhs)
  real :: ad(ndir, lda, n), bd(ndir, ldb, nrhs)
  real :: a_orig(lda, n), b_orig(ldb, nrhs), ad_orig(ndir, lda, n), bd_orig(ndir, ldb, nrhs)
  real :: r(n), c(n), work(4 * n), ferr(nrhs), berr(nrhs), rcond
  character(len=1) :: equed
  real :: a_plus(lda, n), a_minus(lda, n), b_plus(ldb, nrhs), b_minus(ldb, nrhs)
  real :: af_w(ldaf, n), x_plus(ldx, nrhs), x_minus(ldx, nrhs)
  real :: central_diff, rel_err, max_err

  external :: sgesvx, sgesvx_dv
  interface
    subroutine slarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      real, intent(out) :: x(*)
    end subroutine
  end interface

  write (*, '(1x,a)') '========================================'
  write (*, '(1x,a)') 'Testing SGESVX_DV'
  write (*, '(1x,a)') '========================================'

  strict_ok = .false.
  do strict_try = 1, strict_mat_max_try
    iseed = (/4092, MOD(2101+(42 + strict_try - 1)*7, 4096), MOD(1595+(42 + strict_try - 1)*13, 4096), 2*MOD(517+(42 + strict_try - 1)*19, 2048)+1/)
    do j = 1, n
      do i = 1, n
        call slarnv(1, iseed, 1, rval)
        a_orig(i, j) = (rval(1) * 2.0e0 - 1.0e0) * 0.3e0
      end do
      a_orig(j, j) = a_orig(j, j) + real(n)
    end do
    do j = 1, nrhs
      do i = 1, n
        call slarnv(1, iseed, 1, rval)
        b_orig(i, j) = rval(1) * 2.0e0 - 1.0e0
      end do
    end do
    do idir = 1, ndir
      do j = 1, n
        do i = 1, n
          call slarnv(1, iseed, 1, rval)
          ad_orig(idir, i, j) = rval(1) * 2.0e0 - 1.0e0
        end do
      end do
      do j = 1, nrhs
        do i = 1, n
          call slarnv(1, iseed, 1, rval)
          bd_orig(idir, i, j) = rval(1) * 2.0e0 - 1.0e0
        end do
      end do
    end do
    strict_ok = lapack_strict_check_sgesvx(n, a_orig, lda)
    if (strict_ok) exit
  end do
  if (.not. strict_ok) then
    write (*, *) 'FAIL: strict check exhausted tries'
    stop 1
  end if

  trans_values(1) = 'N'
  trans_values(2) = 'T'
  do trans_idx = 1, 2
    trans = trans_values(trans_idx)
    write (*, *) 'Case: TRANS=', trans

  a = a_orig
  af = 0.0e0
  b = b_orig
  ad = ad_orig
  bd = bd_orig
  equed = 'N'
  call sgesvx_dv(fact, trans, n, nrhs, a, ad, lda, af, ldaf, ipiv, equed, r, c, b, bd, ldb, x, ldx, rcond, ferr, berr, &
      work, iwork, info, ndir)
  if (info /= 0) then
    write (*, *) 'ERROR: SGESVX_DV info = ', info
    stop 1
  end if

  max_err = 0.0e0
  do idir = 1, ndir
    do j = 1, nrhs
      do i = 1, n
        a_plus = a_orig + h * ad_orig(idir, :, :)
        b_plus = b_orig + h * bd_orig(idir, :, :)
        af_w = 0.0e0
        equed = 'N'
        call sgesvx(fact, trans, n, nrhs, a_plus, lda, af_w, ldaf, ipiv, equed, r, c, b_plus, ldb, x_plus, ldx, rcond, ferr, &
            berr, work, iwork, info_fd)
        if (info_fd /= 0) stop 0
        a_minus = a_orig - h * ad_orig(idir, :, :)
        b_minus = b_orig - h * bd_orig(idir, :, :)
        af_w = 0.0e0
        equed = 'N'
        call sgesvx(fact, trans, n, nrhs, a_minus, lda, af_w, ldaf, ipiv, equed, r, c, b_minus, ldb, x_minus, ldx, rcond, &
            ferr, berr, work, iwork, info_fd)
        if (info_fd /= 0) stop 0
        central_diff = (x_plus(i, j) - x_minus(i, j)) / (2.0e0 * h)
        if (abs(bd(idir, i, j)) > 1.0e-10) then
          rel_err = abs(central_diff - bd(idir, i, j)) / abs(bd(idir, i, j))
        else
          rel_err = abs(central_diff - bd(idir, i, j))
        end if
        max_err = max(max_err, rel_err)
        if (rel_err > 5.0e-2) then
          write (*, *) 'FAIL idir,i,j,rel', idir, i, j, rel_err
          stop 1
        end if
      end do
    end do
  end do

  write (*, '(1x,a,es12.4)') 'Max relative error (dX): ', max_err
  end do
  write (*, '(1x,a)') 'All tests completed successfully.'
end program test_sgesvx_dv
