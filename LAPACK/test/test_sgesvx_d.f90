! Test SGESVX_D vs central FD (FACT='N'; TRANS='N' and 'T'; expert primal, implicit triangular stage AD).
program test_sgesvx_d
  use lapack_linear_test_helpers, only: lapack_strict_check_sgesvx
  implicit none

  integer, parameter :: n = 5, nrhs = 2, lda = n, ldaf = n, ldx = n, ldb = n
  real, parameter :: h = 1.0e-3
  character(len=1), parameter :: fact = 'N'
  character(len=1) :: trans
  character(len=1) :: trans_values(2)
  integer :: trans_idx

  integer, parameter :: strict_mat_max_try = 128
  integer :: strict_try
  logical :: strict_ok

  integer :: info, info_fd, i, j
  integer :: ipiv(n), iwork(n), iseed(4)
  real :: rval(1)
  real :: a(lda, n), af(ldaf, n), b(ldb, nrhs), x(ldx, nrhs)
  real :: ad(lda, n), bd(ldb, nrhs)
  real :: a_orig(lda, n), b_orig(ldb, nrhs)
  real :: ad_orig(lda, n), bd_orig(ldb, nrhs)
  real :: r(n), c(n), work(4 * n), ferr(nrhs), berr(nrhs), rcond
  character(len=1) :: equed
  real :: a_plus(lda, n), a_minus(lda, n)
  real :: b_plus(ldb, nrhs), b_minus(ldb, nrhs)
  real :: af_w(ldaf, n), x_plus(ldx, nrhs), x_minus(ldx, nrhs)
  real :: max_err, rel_err, central_diff

  external :: sgesvx, sgesvx_d
  interface
    subroutine slarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      real, intent(out) :: x(*)
    end subroutine
  end interface

  write (*, '(1x,a)') '========================================'
  write (*, '(1x,a)') 'Testing SGESVX_D (forward)'
  write (*, '(1x,a)') '========================================'

  trans_values(1) = 'N'
  trans_values(2) = 'T'

  strict_ok = .false.
  do strict_try = 1, strict_mat_max_try
    iseed = (/2733, MOD(1214+(42 + strict_try - 1)*7, 4096), MOD(3816+(42 + strict_try - 1)*13, 4096), 2*MOD(1589+(42 + strict_try - 1)*19, 2048)+1/)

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

    do j = 1, n
      do i = 1, n
        call slarnv(1, iseed, 1, rval)
        ad_orig(i, j) = rval(1) * 2.0e0 - 1.0e0
      end do
    end do

    do j = 1, nrhs
      do i = 1, n
        call slarnv(1, iseed, 1, rval)
        bd_orig(i, j) = rval(1) * 2.0e0 - 1.0e0
      end do
    end do

    strict_ok = lapack_strict_check_sgesvx(n, a_orig, lda)
    if (strict_ok) exit
  end do
  if (.not. strict_ok) then
    write (*, *) 'FAIL: strict matrix check (SGESVX) exhausted tries'
    stop 1
  end if

  do trans_idx = 1, 2
    trans = trans_values(trans_idx)
    write (*, *) 'Case: TRANS=', trans

    a = a_orig
    af = 0.0e0
    b = b_orig
    equed = 'N'
    call sgesvx(fact, trans, n, nrhs, a, lda, af, ldaf, ipiv, equed, r, c, b, ldb, x, ldx, &
        rcond, ferr, berr, work, iwork, info)
    if (info /= 0) then
      write (*, *) 'ERROR: SGESVX returned info = ', info
      stop 1
    end if

    ad = ad_orig
    bd = bd_orig
    call sgesvx_d(trans, n, nrhs, ad, lda, af, ldaf, ipiv, x, ldx, bd, ldb, info)
    if (info /= 0) then
      write (*, *) 'ERROR: SGESVX_D returned info = ', info
      stop 1
    end if

    max_err = 0.0e0
    do j = 1, nrhs
      do i = 1, n
        a_plus = a_orig + h * ad_orig
        b_plus = b_orig + h * bd_orig
        af_w = 0.0e0
        equed = 'N'
        call sgesvx(fact, trans, n, nrhs, a_plus, lda, af_w, ldaf, ipiv, equed, r, c, b_plus, ldb, &
            x_plus, ldx, rcond, ferr, berr, work, iwork, info_fd)
        if (info_fd /= 0) then
          write (*, *) 'SKIP: SGESVX (+h) failed, info = ', info_fd
          stop 0
        end if

        a_minus = a_orig - h * ad_orig
        b_minus = b_orig - h * bd_orig
        af_w = 0.0e0
        equed = 'N'
        call sgesvx(fact, trans, n, nrhs, a_minus, lda, af_w, ldaf, ipiv, equed, r, c, b_minus, ldb, &
            x_minus, ldx, rcond, ferr, berr, work, iwork, info_fd)
        if (info_fd /= 0) then
          write (*, *) 'SKIP: SGESVX (-h) failed, info = ', info_fd
          stop 0
        end if

        central_diff = (x_plus(i, j) - x_minus(i, j)) / (2.0e0 * h)
        if (abs(bd(i, j)) > 1.0e-10) then
          rel_err = abs(central_diff - bd(i, j)) / abs(bd(i, j))
        else
          rel_err = abs(central_diff - bd(i, j))
        end if
        max_err = max(max_err, rel_err)
        if (rel_err > 5.0e-2) then
          write (*, *) 'FAIL: rel_err at TRANS,(i,j)=', trans, i, j, rel_err
          stop 1
        end if
      end do
    end do

    write (*, '(1x,a,es12.4)') 'Max relative error (dX): ', max_err
  end do

  write (*, '(1x,a)') 'All tests completed successfully.'
end program test_sgesvx_d
