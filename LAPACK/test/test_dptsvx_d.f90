! Test DPTSVX_D vs central FD (FACT='N', SPD tridiagonal).
program test_dptsvx_d
  use lapack_linear_test_helpers, only: lapack_strict_check_dptsvx
  implicit none

  integer, parameter :: n = 5, nrhs = 2, ldb = n, ldx = n
  integer, parameter :: nm1 = max(1, n - 1)
  double precision, parameter :: h = 1.0d-6
  character(len=1), parameter :: fact = 'N'

  integer, parameter :: strict_mat_max_try = 128
  integer :: strict_try
  logical :: strict_ok

  integer :: info, info_fd, i, j
  integer :: iseed(4)
  double precision :: rval(1)
  double precision :: d(n), e(nm1), df(n), ef(nm1), b(ldb, nrhs), x(ldx, nrhs)
  double precision :: dd(n), de(nm1), bd(ldb, nrhs)
  double precision :: d_orig(n), e_orig(nm1), b_orig(ldb, nrhs)
  double precision :: dd_orig(n), de_orig(nm1), bd_orig(ldb, nrhs)
  double precision :: work(2 * n), ferr(nrhs), berr(nrhs), rcond
  double precision :: d_plus(n), d_minus(n), e_plus(nm1), e_minus(nm1)
  double precision :: b_plus(ldb, nrhs), b_minus(ldb, nrhs)
  double precision :: df_w(n), ef_w(nm1), x_plus(ldx, nrhs), x_minus(ldx, nrhs)
  double precision :: max_err, rel_err, central_diff

  external :: dptsvx, dptsvx_d
  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
    end subroutine
  end interface

  write (*, '(1x,a)') '========================================'
  write (*, '(1x,a)') 'Testing DPTSVX_D (forward)'
  write (*, '(1x,a)') '========================================'

  strict_ok = .false.
  do strict_try = 1, strict_mat_max_try
    iseed = (/3176, MOD(3449+(42 + strict_try - 1)*7, 4096), MOD(3113+(42 + strict_try - 1)*13, 4096), 2*MOD(965+(42 + strict_try - 1)*19, 2048)+1/)

    do i = 1, n
      d_orig(i) = 2.0d0 * dble(n)
    end do
    do i = 1, nm1
      call dlarnv(1, iseed, 1, rval)
      e_orig(i) = (rval(1) * 2.0d0 - 1.0d0) * 0.2d0
      d_orig(i) = d_orig(i) + abs(e_orig(i))
      d_orig(i + 1) = d_orig(i + 1) + abs(e_orig(i))
    end do

    do j = 1, nrhs
      do i = 1, n
        call dlarnv(1, iseed, 1, rval)
        b_orig(i, j) = rval(1) * 2.0d0 - 1.0d0
      end do
    end do

    do i = 1, n
      call dlarnv(1, iseed, 1, rval)
      dd_orig(i) = (rval(1) * 2.0d0 - 1.0d0) * 0.1d0
    end do
    do i = 1, nm1
      call dlarnv(1, iseed, 1, rval)
      de_orig(i) = (rval(1) * 2.0d0 - 1.0d0) * 0.1d0
    end do

    do j = 1, nrhs
      do i = 1, n
        call dlarnv(1, iseed, 1, rval)
        bd_orig(i, j) = rval(1) * 2.0d0 - 1.0d0
      end do
    end do

    strict_ok = lapack_strict_check_dptsvx(n, d_orig, e_orig)
    if (strict_ok) exit
  end do
  if (.not. strict_ok) then
    write (*, *) 'FAIL: strict matrix check (DPTSVX) exhausted tries'
    stop 1
  end if

  d = d_orig
  e = e_orig
  b = b_orig
  call dptsvx(fact, n, nrhs, d, e, df, ef, b, ldb, x, ldx, rcond, ferr, berr, work, info)
  if (info /= 0) then
    write (*, *) 'ERROR: DPTSVX returned info = ', info
    stop 1
  end if

  dd = dd_orig
  de = de_orig
  bd = bd_orig
  call dptsvx_d(n, nrhs, dd, de, df, ef, x, ldx, bd, ldb, info)
  if (info /= 0) then
    write (*, *) 'ERROR: DPTSVX_D returned info = ', info
    stop 1
  end if

  max_err = 0.0d0
  do j = 1, nrhs
    do i = 1, n
      d_plus = d_orig + h * dd_orig
      e_plus = e_orig + h * de_orig
      b_plus = b_orig + h * bd_orig
      call dptsvx(fact, n, nrhs, d_plus, e_plus, df_w, ef_w, b_plus, ldb, x_plus, ldx, rcond, ferr, berr, work, info_fd)
      if (info_fd /= 0) then
        write (*, *) 'SKIP: DPTSVX (+h) info = ', info_fd
        stop 0
      end if

      d_minus = d_orig - h * dd_orig
      e_minus = e_orig - h * de_orig
      b_minus = b_orig - h * bd_orig
      call dptsvx(fact, n, nrhs, d_minus, e_minus, df_w, ef_w, b_minus, ldb, x_minus, ldx, rcond, ferr, berr, work, info_fd)
      if (info_fd /= 0) then
        write (*, *) 'SKIP: DPTSVX (-h) info = ', info_fd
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
        write (*, *) 'FAIL: rel_err at (i,j)=', i, j, rel_err
        stop 1
      end if
    end do
  end do

  write (*, '(1x,a,es12.4)') 'Max relative error (dX): ', max_err
  write (*, '(1x,a)') 'All tests completed successfully.'
end program test_dptsvx_d
