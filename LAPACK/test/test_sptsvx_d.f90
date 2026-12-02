! Test SPTSVX_D vs central FD (FACT='N', SPD tridiagonal).
program test_sptsvx_d
  use lapack_linear_test_helpers, only: lapack_strict_check_sptsvx
  implicit none

  integer, parameter :: n = 5, nrhs = 2, ldb = n, ldx = n
  integer, parameter :: nm1 = max(1, n - 1)
  real, parameter :: h = 1.0e-3
  character(len=1), parameter :: fact = 'N'

  integer, parameter :: strict_mat_max_try = 128
  integer :: strict_try
  logical :: strict_ok

  integer :: info, info_fd, i, j
  integer :: iseed(4)
  real :: rval(1)
  real :: d(n), e(nm1), df(n), ef(nm1), b(ldb, nrhs), x(ldx, nrhs)
  real :: dd(n), de(nm1), bd(ldb, nrhs)
  real :: d_orig(n), e_orig(nm1), b_orig(ldb, nrhs)
  real :: dd_orig(n), de_orig(nm1), bd_orig(ldb, nrhs)
  real :: work(2 * n), ferr(nrhs), berr(nrhs), rcond
  real :: d_plus(n), d_minus(n), e_plus(nm1), e_minus(nm1)
  real :: b_plus(ldb, nrhs), b_minus(ldb, nrhs)
  real :: df_w(n), ef_w(nm1), x_plus(ldx, nrhs), x_minus(ldx, nrhs)
  real :: max_err, rel_err, central_diff

  external :: sptsvx, sptsvx_d
  interface
    subroutine slarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      real, intent(out) :: x(*)
    end subroutine
  end interface

  write (*, '(1x,a)') '========================================'
  write (*, '(1x,a)') 'Testing SPTSVX_D (forward)'
  write (*, '(1x,a)') '========================================'

  strict_ok = .false.
  do strict_try = 1, strict_mat_max_try
    iseed = (/3617, MOD(998+(42 + strict_try - 1)*7, 4096), MOD(1745+(42 + strict_try - 1)*13, 4096), 2*MOD(652+(42 + strict_try - 1)*19, 2048)+1/)

    do i = 1, n
      d_orig(i) = 2.0e0 * real(n)
    end do
    do i = 1, nm1
      call slarnv(1, iseed, 1, rval)
      e_orig(i) = (rval(1) * 2.0e0 - 1.0e0) * 0.2e0
      d_orig(i) = d_orig(i) + abs(e_orig(i))
      d_orig(i + 1) = d_orig(i + 1) + abs(e_orig(i))
    end do

    do j = 1, nrhs
      do i = 1, n
        call slarnv(1, iseed, 1, rval)
        b_orig(i, j) = rval(1) * 2.0e0 - 1.0e0
      end do
    end do

    do i = 1, n
      call slarnv(1, iseed, 1, rval)
      dd_orig(i) = (rval(1) * 2.0e0 - 1.0e0) * 0.1e0
    end do
    do i = 1, nm1
      call slarnv(1, iseed, 1, rval)
      de_orig(i) = (rval(1) * 2.0e0 - 1.0e0) * 0.1e0
    end do

    do j = 1, nrhs
      do i = 1, n
        call slarnv(1, iseed, 1, rval)
        bd_orig(i, j) = rval(1) * 2.0e0 - 1.0e0
      end do
    end do

    strict_ok = lapack_strict_check_sptsvx(n, d_orig, e_orig)
    if (strict_ok) exit
  end do
  if (.not. strict_ok) then
    write (*, *) 'FAIL: strict matrix check (SPTSVX) exhausted tries'
    stop 1
  end if

  d = d_orig
  e = e_orig
  b = b_orig
  call sptsvx(fact, n, nrhs, d, e, df, ef, b, ldb, x, ldx, rcond, ferr, berr, work, info)
  if (info /= 0) then
    write (*, *) 'ERROR: SPTSVX returned info = ', info
    stop 1
  end if

  dd = dd_orig
  de = de_orig
  bd = bd_orig
  call sptsvx_d(n, nrhs, dd, de, df, ef, x, ldx, bd, ldb, info)
  if (info /= 0) then
    write (*, *) 'ERROR: SPTSVX_D returned info = ', info
    stop 1
  end if

  max_err = 0.0e0
  do j = 1, nrhs
    do i = 1, n
      d_plus = d_orig + h * dd_orig
      e_plus = e_orig + h * de_orig
      b_plus = b_orig + h * bd_orig
      call sptsvx(fact, n, nrhs, d_plus, e_plus, df_w, ef_w, b_plus, ldb, x_plus, ldx, rcond, ferr, berr, work, info_fd)
      if (info_fd /= 0) then
        write (*, *) 'SKIP: SPTSVX (+h) info = ', info_fd
        stop 0
      end if

      d_minus = d_orig - h * dd_orig
      e_minus = e_orig - h * de_orig
      b_minus = b_orig - h * bd_orig
      call sptsvx(fact, n, nrhs, d_minus, e_minus, df_w, ef_w, b_minus, ldb, x_minus, ldx, rcond, ferr, berr, work, info_fd)
      if (info_fd /= 0) then
        write (*, *) 'SKIP: SPTSVX (-h) info = ', info_fd
        stop 0
      end if

      central_diff = (x_plus(i, j) - x_minus(i, j)) / (2.0e0 * h)
      if (abs(bd(i, j)) > 1.0e-10) then
        rel_err = abs(central_diff - bd(i, j)) / abs(bd(i, j))
      else
        rel_err = abs(central_diff - bd(i, j))
      end if
      max_err = max(max_err, rel_err)
      if (rel_err > 5.0e-3) then
        write (*, *) 'FAIL: rel_err at (i,j)=', i, j, rel_err
        stop 1
      end if
    end do
  end do

  write (*, '(1x,a,es12.4)') 'Max relative error (dX): ', max_err
  write (*, '(1x,a)') 'All tests completed successfully.'
end program test_sptsvx_d
