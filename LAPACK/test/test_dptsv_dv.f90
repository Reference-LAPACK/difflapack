! Vector forward test for DPTSV_DV vs central FD.
program test_dptsv_dv
  use lapack_linear_test_helpers, only: lapack_strict_check_dptsv
  implicit none

  integer, parameter :: n = 5, nrhs = 2, ldb = n, ndir = 2
  integer, parameter :: nm1 = n - 1
  double precision, parameter :: h = 1.0d-6

  integer, parameter :: strict_mat_max_try = 128
  integer :: strict_try
  logical :: strict_ok

  integer :: info, info_fd, i, j, idir
  integer :: iseed(4)
  double precision :: rval(1)

  double precision :: d(n), e(nm1), b(ldb, nrhs)
  double precision :: d_orig(n), e_orig(nm1), b_orig(ldb, nrhs)
  double precision :: dd(ndir, n), de(ndir, nm1), bd(ndir, ldb, nrhs)
  double precision :: dd_orig(ndir, n), de_orig(ndir, nm1), bd_orig(ndir, ldb, nrhs)
  double precision :: d_plus(n), d_minus(n), e_plus(nm1), e_minus(nm1)
  double precision :: b_plus(ldb, nrhs), b_minus(ldb, nrhs)
  double precision :: central_diff, rel_err, max_err

  external :: dptsv, dptsv_dv
  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
    end subroutine
  end interface

  write (*, '(1x,a)') '========================================'
  write (*, '(1x,a)') 'Testing DPTSV_DV (vector forward)'
  write (*, '(1x,a)') '========================================'

  strict_ok = .false.
  do strict_try = 1, strict_mat_max_try
    iseed = (/2637, MOD(2381+(42 + strict_try - 1)*7, 4096), MOD(1626+(42 + strict_try - 1)*13, 4096), 2*MOD(744+(42 + strict_try - 1)*19, 2048)+1/)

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

    do idir = 1, ndir
      do i = 1, n
        call dlarnv(1, iseed, 1, rval)
        dd_orig(idir, i) = (rval(1) * 2.0d0 - 1.0d0) * 0.1d0
      end do
      do i = 1, nm1
        call dlarnv(1, iseed, 1, rval)
        de_orig(idir, i) = (rval(1) * 2.0d0 - 1.0d0) * 0.1d0
      end do
      do j = 1, nrhs
        do i = 1, n
          call dlarnv(1, iseed, 1, rval)
          bd_orig(idir, i, j) = rval(1) * 2.0d0 - 1.0d0
        end do
      end do
    end do

    strict_ok = lapack_strict_check_dptsv(n, d_orig, e_orig)
    if (strict_ok) exit
  end do
  if (.not. strict_ok) then
    write (*, *) 'FAIL: strict matrix check (DPTSV) exhausted tries'
    stop 1
  end if

  d = d_orig
  e = e_orig
  b = b_orig
  dd = dd_orig
  de = de_orig
  bd = bd_orig
  call dptsv_dv(n, nrhs, d, dd, e, de, b, bd, ldb, info, ndir)
  if (info /= 0) then
    write (*, *) 'ERROR: DPTSV_DV returned info = ', info
    stop 1
  end if

  max_err = 0.0d0
  do idir = 1, ndir
    do j = 1, nrhs
      do i = 1, n
        d_plus = d_orig + h * dd_orig(idir, :)
        e_plus = e_orig + h * de_orig(idir, :)
        b_plus = b_orig + h * bd_orig(idir, :, :)
        call dptsv(n, nrhs, d_plus, e_plus, b_plus, ldb, info_fd)
        if (info_fd /= 0) then
          write (*, *) 'SKIP: perturbed + solve failed, info = ', info_fd
          stop 0
        end if

        d_minus = d_orig - h * dd_orig(idir, :)
        e_minus = e_orig - h * de_orig(idir, :)
        b_minus = b_orig - h * bd_orig(idir, :, :)
        call dptsv(n, nrhs, d_minus, e_minus, b_minus, ldb, info_fd)
        if (info_fd /= 0) then
          write (*, *) 'SKIP: perturbed - solve failed, info = ', info_fd
          stop 0
        end if

        central_diff = (b_plus(i, j) - b_minus(i, j)) / (2.0d0 * h)
        if (abs(bd(idir, i, j)) > 1.0d-10) then
          rel_err = abs(central_diff - bd(idir, i, j)) / abs(bd(idir, i, j))
        else
          rel_err = abs(central_diff - bd(idir, i, j))
        end if
        max_err = max(max_err, rel_err)
        if (rel_err > 5.0d-3) then
          write (*, *) 'FAIL: idir,i,j,rel_err = ', idir, i, j, rel_err
          stop 1
        end if
      end do
    end do
  end do

  write (*, '(1x,a,es12.4)') 'Max relative error (dX): ', max_err
  write (*, '(1x,a)') 'All tests completed successfully.'
end program test_dptsv_dv
