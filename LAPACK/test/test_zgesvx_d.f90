! Test ZGESVX_D vs central FD (FACT='N'; TRANS='N' and 'C'; expert primal, implicit triangular stage AD).
program test_zgesvx_d
  use lapack_linear_test_helpers, only: lapack_strict_check_zgesvx
  implicit none

  integer, parameter :: n = 5, nrhs = 2, lda = n, ldaf = n, ldx = n, ldb = n
  double precision, parameter :: h = 1.0d-6
  character(len=1), parameter :: fact = 'N'
  character(len=1) :: trans
  character(len=1) :: trans_values(2)
  integer :: trans_idx

  integer, parameter :: strict_mat_max_try = 128
  integer :: strict_try
  logical :: strict_ok

  integer :: info, info_fd, i, j
  integer :: ipiv(n), iseed(4)
  double precision :: rwork(2 * n)
  double precision :: rr(1), ri(1)
  double complex :: a(lda, n), af(ldaf, n), b(ldb, nrhs), x(ldx, nrhs)
  double complex :: ad(lda, n), bd(ldb, nrhs)
  double complex :: a_orig(lda, n), b_orig(ldb, nrhs)
  double complex :: ad_orig(lda, n), bd_orig(ldb, nrhs)
  double complex :: work(2 * n)
  double precision :: r(n), c(n), ferr(nrhs), berr(nrhs), rcond
  character(len=1) :: equed
  double complex :: a_plus(lda, n), a_minus(lda, n)
  double complex :: b_plus(ldb, nrhs), b_minus(ldb, nrhs)
  double complex :: af_w(ldaf, n), x_plus(ldx, nrhs), x_minus(ldx, nrhs)
  double complex :: central_diff
  double precision :: max_err, rel_err

  external :: zgesvx, zgesvx_d
  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
    end subroutine
  end interface

  write (*, '(1x,a)') '========================================'
  write (*, '(1x,a)') 'Testing ZGESVX_D (forward)'
  write (*, '(1x,a)') '========================================'

  trans_values(1) = 'N'
  trans_values(2) = 'C'

  strict_ok = .false.
  do strict_try = 1, strict_mat_max_try
    iseed = (/770, MOD(3167+(42 + strict_try - 1)*7, 4096), MOD(2399+(42 + strict_try - 1)*13, 4096), 2*MOD(22+(42 + strict_try - 1)*19, 2048)+1/)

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

    do j = 1, n
      do i = 1, n
        call dlarnv(1, iseed, 1, rr)
        call dlarnv(1, iseed, 1, ri)
        ad_orig(i, j) = dcmplx(rr(1) * 2.0d0 - 1.0d0, ri(1) * 2.0d0 - 1.0d0)
      end do
    end do

    do j = 1, nrhs
      do i = 1, n
        call dlarnv(1, iseed, 1, rr)
        call dlarnv(1, iseed, 1, ri)
        bd_orig(i, j) = dcmplx(rr(1) * 2.0d0 - 1.0d0, ri(1) * 2.0d0 - 1.0d0)
      end do
    end do

    strict_ok = lapack_strict_check_zgesvx(n, a_orig, lda)
    if (strict_ok) exit
  end do
  if (.not. strict_ok) then
    write (*, *) 'FAIL: strict matrix check (ZGESVX) exhausted tries'
    stop 1
  end if

  do trans_idx = 1, 2
    trans = trans_values(trans_idx)
    write (*, *) 'Case: TRANS=', trans

    a = a_orig
    af = (0.0d0, 0.0d0)
    b = b_orig
    equed = 'N'
    call zgesvx(fact, trans, n, nrhs, a, lda, af, ldaf, ipiv, equed, r, c, b, ldb, x, ldx,  &
        rcond, ferr, berr, work, rwork, info)
    if (info /= 0) then
      write (*, *) 'ERROR: ZGESVX returned info = ', info
      stop 1
    end if

    ad = ad_orig
    bd = bd_orig
    call zgesvx_d(trans, n, nrhs, ad, lda, af, ldaf, ipiv, x, ldx, bd, ldb, info)
    if (info /= 0) then
      write (*, *) 'ERROR: ZGESVX_D returned info = ', info
      stop 1
    end if

    max_err = 0.0d0
    do j = 1, nrhs
      do i = 1, n
        a_plus = a_orig + h * ad_orig
        b_plus = b_orig + h * bd_orig
        af_w = (0.0d0, 0.0d0)
        equed = 'N'
        call zgesvx(fact, trans, n, nrhs, a_plus, lda, af_w, ldaf, ipiv, equed, r, c, b_plus, ldb,  &
        x_plus, ldx, rcond, ferr, berr, work, rwork, info_fd)
        if (info_fd /= 0) then
          write (*, *) 'SKIP: ZGESVX (+h) failed, info = ', info_fd
          stop 0
        end if

        a_minus = a_orig - h * ad_orig
        b_minus = b_orig - h * bd_orig
        af_w = (0.0d0, 0.0d0)
        equed = 'N'
        call zgesvx(fact, trans, n, nrhs, a_minus, lda, af_w, ldaf, ipiv, equed, r, c, b_minus, ldb,  &
        x_minus, ldx, rcond, ferr, berr, work, rwork, info_fd)
        if (info_fd /= 0) then
          write (*, *) 'SKIP: ZGESVX (-h) failed, info = ', info_fd
          stop 0
        end if

        central_diff = (x_plus(i, j) - x_minus(i, j)) / (2.0d0 * h)
        if (abs(bd(i, j)) > 1.0d-10) then
          rel_err = abs(central_diff - bd(i, j)) / abs(bd(i, j))
        else
          rel_err = abs(central_diff - bd(i, j))
        end if
        max_err = max(max_err, rel_err)
        if (rel_err > 5.0d-3) then
          write (*, *) 'FAIL: rel_err at TRANS,(i,j)=', trans, i, j, rel_err
          stop 1
        end if
      end do
    end do

    write (*, '(1x,a,es12.4)') 'Max relative error (dX): ', max_err
  end do

  write (*, '(1x,a)') 'All tests completed successfully.'
end program test_zgesvx_d
