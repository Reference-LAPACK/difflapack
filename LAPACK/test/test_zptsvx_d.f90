! Test ZPTSVX_D vs central FD (FACT='N'; D real, E complex off-diagonal).
program test_zptsvx_d
  use lapack_linear_test_helpers, only: lapack_strict_check_zptsvx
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
  double precision :: rr(1), ri(1)

  double precision :: d(n), dd(n), df(n)
  complex*16 :: e(nm1), de(nm1), ef(nm1)
  double precision :: d_orig(n), dd_orig(n)
  complex*16 :: e_orig(nm1), de_orig(nm1)
  complex*16 :: b(ldb, nrhs), x(ldx, nrhs), bd(ldb, nrhs)
  complex*16 :: b_orig(ldb, nrhs), bd_orig(ldb, nrhs)
  complex*16 :: work(2 * n)
  double precision :: rwork(n), ferr(nrhs), berr(nrhs), rcond
  double precision :: d_plus(n), d_minus(n)
  complex*16 :: e_plus(nm1), e_minus(nm1)
  complex*16 :: b_plus(ldb, nrhs), b_minus(ldb, nrhs)
  double precision :: df_w(n)
  complex*16 :: ef_w(nm1), x_plus(ldx, nrhs), x_minus(ldx, nrhs)
  double precision :: max_err, rel_err
  complex*16 :: central_diff

  external :: zptsvx, zptsvx_d
  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
    end subroutine
  end interface

  write (*, '(1x,a)') '========================================'
  write (*, '(1x,a)') 'Testing ZPTSVX_D (forward)'
  write (*, '(1x,a)') '========================================'

  strict_ok = .false.
  do strict_try = 1, strict_mat_max_try
    iseed = (/1501, MOD(3218+(42 + strict_try - 1)*7, 4096), MOD(900+(42 + strict_try - 1)*13, 4096), 2*MOD(1639+(42 + strict_try - 1)*19, 2048)+1/)

    do i = 1, n
      d_orig(i) = 2.0d0 * dble(n)
    end do
    do i = 1, nm1
      call dlarnv(1, iseed, 1, rr); call dlarnv(1, iseed, 1, ri)
      e_orig(i) = cmplx((rr(1) * 2.0d0 - 1.0d0) * 0.2d0, (ri(1) * 2.0d0 - 1.0d0) * 0.2d0, 8)
      d_orig(i) = d_orig(i) + abs(e_orig(i))
      d_orig(i + 1) = d_orig(i + 1) + abs(e_orig(i))
    end do

    do j = 1, nrhs
      do i = 1, n
        call dlarnv(1, iseed, 1, rr); call dlarnv(1, iseed, 1, ri)
        b_orig(i, j) = cmplx(rr(1) * 2.0d0 - 1.0d0, ri(1) * 2.0d0 - 1.0d0, 8)
      end do
    end do

    do i = 1, n
      call dlarnv(1, iseed, 1, rr)
      dd_orig(i) = (rr(1) * 2.0d0 - 1.0d0) * 0.1d0
    end do
    do i = 1, nm1
      call dlarnv(1, iseed, 1, rr); call dlarnv(1, iseed, 1, ri)
      de_orig(i) = cmplx((rr(1) * 2.0d0 - 1.0d0) * 0.1d0, (ri(1) * 2.0d0 - 1.0d0) * 0.1d0, 8)
    end do

    do j = 1, nrhs
      do i = 1, n
        call dlarnv(1, iseed, 1, rr); call dlarnv(1, iseed, 1, ri)
        bd_orig(i, j) = cmplx(rr(1) * 2.0d0 - 1.0d0, ri(1) * 2.0d0 - 1.0d0, 8)
      end do
    end do

    strict_ok = lapack_strict_check_zptsvx(n, d_orig, e_orig)
    if (strict_ok) exit
  end do
  if (.not. strict_ok) then
    write (*, *) 'FAIL: strict matrix check (ZPTSVX) exhausted tries'
    stop 1
  end if

  d = d_orig
  e = e_orig
  b = b_orig
  call zptsvx(fact, n, nrhs, d, e, df, ef, b, ldb, x, ldx, rcond, ferr, berr, work, rwork, info)
  if (info /= 0) then
    write (*, *) 'ERROR: ZPTSVX returned info = ', info
    stop 1
  end if

  dd = dd_orig
  de = de_orig
  bd = bd_orig
  call zptsvx_d(n, nrhs, dd, de, df, ef, x, ldx, bd, ldb, info)
  if (info /= 0) then
    write (*, *) 'ERROR: ZPTSVX_D returned info = ', info
    stop 1
  end if

  max_err = 0.0d0
  do j = 1, nrhs
    do i = 1, n
      d_plus = d_orig + h * dd_orig
      e_plus = e_orig + h * de_orig
      b_plus = b_orig + h * bd_orig
      call zptsvx(fact, n, nrhs, d_plus, e_plus, df_w, ef_w, b_plus, ldb, x_plus, ldx, rcond, ferr, berr, work, rwork, info_fd)
      if (info_fd /= 0) then
        write (*, *) 'SKIP: ZPTSVX (+h) info = ', info_fd
        stop 0
      end if

      d_minus = d_orig - h * dd_orig
      e_minus = e_orig - h * de_orig
      b_minus = b_orig - h * bd_orig
      call zptsvx(fact, n, nrhs, d_minus, e_minus, df_w, ef_w, b_minus, ldb, x_minus, ldx, rcond, ferr, berr, work, rwork, &
          info_fd)
      if (info_fd /= 0) then
        write (*, *) 'SKIP: ZPTSVX (-h) info = ', info_fd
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
end program test_zptsvx_d
