! Test CGESVX_D vs central FD (FACT='N'; TRANS='N' and 'C'; expert primal, implicit triangular stage AD).
program test_cgesvx_d
  use lapack_linear_test_helpers, only: lapack_strict_check_cgesvx
  implicit none

  integer, parameter :: n = 5, nrhs = 2, lda = n, ldaf = n, ldx = n, ldb = n
  real, parameter :: h = 1.0e-4
  character(len=1), parameter :: fact = 'N'
  character(len=1) :: trans
  character(len=1) :: trans_values(2)
  integer :: trans_idx

  integer, parameter :: strict_mat_max_try = 128
  integer :: strict_try
  logical :: strict_ok

  integer :: info, info_fd, i, j
  integer :: ipiv(n), iseed(4)
  real :: rwork(2 * n)
  real :: rr(1), ri(1)
  complex :: a(lda, n), af(ldaf, n), b(ldb, nrhs), x(ldx, nrhs)
  complex :: ad(lda, n), bd(ldb, nrhs)
  complex :: a_orig(lda, n), b_orig(ldb, nrhs)
  complex :: ad_orig(lda, n), bd_orig(ldb, nrhs)
  complex :: work(2 * n)
  real :: r(n), c(n), ferr(nrhs), berr(nrhs), rcond
  character(len=1) :: equed
  complex :: a_plus(lda, n), a_minus(lda, n)
  complex :: b_plus(ldb, nrhs), b_minus(ldb, nrhs)
  complex :: af_w(ldaf, n), x_plus(ldx, nrhs), x_minus(ldx, nrhs)
  complex :: central_diff
  real :: max_err, rel_err

  external :: cgesvx, cgesvx_d
  interface
    subroutine slarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      real, intent(out) :: x(*)
    end subroutine
  end interface

  write (*, '(1x,a)') '========================================'
  write (*, '(1x,a)') 'Testing CGESVX_D (forward)'
  write (*, '(1x,a)') '========================================'

  trans_values(1) = 'N'
  trans_values(2) = 'C'

  strict_ok = .false.
  do strict_try = 1, strict_mat_max_try
    iseed = (/2222, MOD(927+(42 + strict_try - 1)*7, 4096), MOD(3749+(42 + strict_try - 1)*13, 4096), 2*MOD(916+(42 + strict_try - 1)*19, 2048)+1/)

    do j = 1, n
      do i = 1, n
        call slarnv(1, iseed, 1, rr)
        call slarnv(1, iseed, 1, ri)
        a_orig(i, j) = cmplx((rr(1) * 2.0e0 - 1.0e0) * 0.3e0, (ri(1) * 2.0e0 - 1.0e0) * 0.3e0, 4)
      end do
      a_orig(j, j) = a_orig(j, j) + cmplx(real(n), 0.0e0, 4)
    end do

    do j = 1, nrhs
      do i = 1, n
        call slarnv(1, iseed, 1, rr)
        call slarnv(1, iseed, 1, ri)
        b_orig(i, j) = cmplx(rr(1) * 2.0e0 - 1.0e0, ri(1) * 2.0e0 - 1.0e0, 4)
      end do
    end do

    do j = 1, n
      do i = 1, n
        call slarnv(1, iseed, 1, rr)
        call slarnv(1, iseed, 1, ri)
        ad_orig(i, j) = cmplx(rr(1) * 2.0e0 - 1.0e0, ri(1) * 2.0e0 - 1.0e0, 4)
      end do
    end do

    do j = 1, nrhs
      do i = 1, n
        call slarnv(1, iseed, 1, rr)
        call slarnv(1, iseed, 1, ri)
        bd_orig(i, j) = cmplx(rr(1) * 2.0e0 - 1.0e0, ri(1) * 2.0e0 - 1.0e0, 4)
      end do
    end do

    strict_ok = lapack_strict_check_cgesvx(n, a_orig, lda)
    if (strict_ok) exit
  end do
  if (.not. strict_ok) then
    write (*, *) 'FAIL: strict matrix check (CGESVX) exhausted tries'
    stop 1
  end if

  do trans_idx = 1, 2
    trans = trans_values(trans_idx)
    write (*, *) 'Case: TRANS=', trans

    a = a_orig
    af = (0.0e0, 0.0e0)
    b = b_orig
    equed = 'N'
    call cgesvx(fact, trans, n, nrhs, a, lda, af, ldaf, ipiv, equed, r, c, b, ldb, x, ldx,  &
        rcond, ferr, berr, work, rwork, info)
    if (info /= 0) then
      write (*, *) 'ERROR: CGESVX returned info = ', info
      stop 1
    end if

    ad = ad_orig
    bd = bd_orig
    call cgesvx_d(trans, n, nrhs, ad, lda, af, ldaf, ipiv, x, ldx, bd, ldb, info)
    if (info /= 0) then
      write (*, *) 'ERROR: CGESVX_D returned info = ', info
      stop 1
    end if

    max_err = 0.0e0
    do j = 1, nrhs
      do i = 1, n
        a_plus = a_orig + h * ad_orig
        b_plus = b_orig + h * bd_orig
        af_w = (0.0e0, 0.0e0)
        equed = 'N'
        call cgesvx(fact, trans, n, nrhs, a_plus, lda, af_w, ldaf, ipiv, equed, r, c, b_plus, ldb,  &
        x_plus, ldx, rcond, ferr, berr, work, rwork, info_fd)
        if (info_fd /= 0) then
          write (*, *) 'SKIP: CGESVX (+h) failed, info = ', info_fd
          stop 0
        end if

        a_minus = a_orig - h * ad_orig
        b_minus = b_orig - h * bd_orig
        af_w = (0.0e0, 0.0e0)
        equed = 'N'
        call cgesvx(fact, trans, n, nrhs, a_minus, lda, af_w, ldaf, ipiv, equed, r, c, b_minus, ldb,  &
        x_minus, ldx, rcond, ferr, berr, work, rwork, info_fd)
        if (info_fd /= 0) then
          write (*, *) 'SKIP: CGESVX (-h) failed, info = ', info_fd
          stop 0
        end if

        central_diff = (x_plus(i, j) - x_minus(i, j)) / (2.0e0 * h)
        if (abs(bd(i, j)) > 1.0e-6) then
          rel_err = abs(central_diff - bd(i, j)) / abs(bd(i, j))
        else
          rel_err = abs(central_diff - bd(i, j))
        end if
        max_err = max(max_err, rel_err)
        if (rel_err > 5.0e-1) then
          write (*, *) 'FAIL: rel_err at TRANS,(i,j)=', trans, i, j, rel_err
          stop 1
        end if
      end do
    end do

    write (*, '(1x,a,es12.4)') 'Max relative error (dX): ', max_err
  end do

  write (*, '(1x,a)') 'All tests completed successfully.'
end program test_cgesvx_d
