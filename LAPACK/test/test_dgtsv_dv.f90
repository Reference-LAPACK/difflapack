! Vector forward test for DGTSV_DV vs central FD.
program test_dgtsv_dv
  use lapack_linear_test_helpers, only: lapack_strict_check_dgtsv
  implicit none

  integer, parameter :: n = 5, nrhs = 2, ldb = n, ndir = 2
  integer, parameter :: nm1 = n - 1
  integer, parameter :: nm2 = max(1, n - 2)
  double precision, parameter :: h = 1.0d-6

  integer, parameter :: strict_mat_max_try = 128
  integer :: strict_try
  logical :: strict_ok

  integer :: info, info_fd, i, j, idir
  integer :: ipiv(n), iseed(4)
  double precision :: rval(1)

  double precision :: dl(nm1), d(n), du(nm1), du2(nm2), b(ldb, nrhs)
  double precision :: dl_orig(nm1), d_orig(n), du_orig(nm1), b_orig(ldb, nrhs)
  double precision :: dldl(ndir, nm1), dd(ndir, n), dudu(ndir, nm1)
  double precision :: dldl_orig(ndir, nm1), dd_orig(ndir, n), dudu_orig(ndir, nm1)
  double precision :: bd(ndir, ldb, nrhs), bd_orig(ndir, ldb, nrhs)
  double precision :: dl_plus(nm1), dl_minus(nm1), d_plus(n), d_minus(n)
  double precision :: du_plus(nm1), du_minus(nm1)
  double precision :: b_plus(ldb, nrhs), b_minus(ldb, nrhs)
  double precision :: central_diff, rel_err, max_err

  external :: dgtsv, dgtsv_dv
  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
    end subroutine
  end interface

  write (*, '(1x,a)') '========================================'
  write (*, '(1x,a)') 'Testing DGTSV_DV (vector forward)'
  write (*, '(1x,a)') '========================================'

  strict_ok = .false.
  do strict_try = 1, strict_mat_max_try
    iseed = (/508, MOD(1321+(42 + strict_try - 1)*7, 4096), MOD(3719+(42 + strict_try - 1)*13, 4096), 2*MOD(838+(42 + strict_try - 1)*19, 2048)+1/)

    do i = 1, n
      d_orig(i) = 3.0d0 * dble(n)
    end do
    do i = 1, nm1
      call dlarnv(1, iseed, 1, rval)
      dl_orig(i) = (rval(1) * 2.0d0 - 1.0d0) * 0.25d0
      call dlarnv(1, iseed, 1, rval)
      du_orig(i) = (rval(1) * 2.0d0 - 1.0d0) * 0.25d0
      d_orig(i) = d_orig(i) + abs(dl_orig(i)) + abs(du_orig(i))
      d_orig(i + 1) = d_orig(i + 1) + abs(dl_orig(i)) + abs(du_orig(i))
    end do

    do j = 1, nrhs
      do i = 1, n
        call dlarnv(1, iseed, 1, rval)
        b_orig(i, j) = rval(1) * 2.0d0 - 1.0d0
      end do
    end do

    do idir = 1, ndir
      do i = 1, nm1
        call dlarnv(1, iseed, 1, rval)
        dldl_orig(idir, i) = (rval(1) * 2.0d0 - 1.0d0) * 0.08d0
        call dlarnv(1, iseed, 1, rval)
        dudu_orig(idir, i) = (rval(1) * 2.0d0 - 1.0d0) * 0.08d0
      end do
      do i = 1, n
        call dlarnv(1, iseed, 1, rval)
        dd_orig(idir, i) = (rval(1) * 2.0d0 - 1.0d0) * 0.08d0
      end do
      do j = 1, nrhs
        do i = 1, n
          call dlarnv(1, iseed, 1, rval)
          bd_orig(idir, i, j) = rval(1) * 2.0d0 - 1.0d0
        end do
      end do
    end do

    strict_ok = lapack_strict_check_dgtsv(n, dl_orig, d_orig, du_orig)
    if (strict_ok) exit
  end do
  if (.not. strict_ok) then
    write (*, *) 'FAIL: strict matrix check (DGTSV) exhausted tries'
    stop 1
  end if

  dl = dl_orig
  d = d_orig
  du = du_orig
  b = b_orig
  dldl = dldl_orig
  dd = dd_orig
  dudu = dudu_orig
  bd = bd_orig
  call dgtsv_dv(n, nrhs, dl, dldl, d, dd, du, dudu, du2, ipiv, b, bd, ldb, info, ndir)
  if (info /= 0) then
    write (*, *) 'ERROR: DGTSV_DV returned info = ', info
    stop 1
  end if

  max_err = 0.0d0
  do idir = 1, ndir
    do j = 1, nrhs
      do i = 1, n
        dl_plus = dl_orig + h * dldl_orig(idir, :)
        d_plus = d_orig + h * dd_orig(idir, :)
        du_plus = du_orig + h * dudu_orig(idir, :)
        b_plus = b_orig + h * bd_orig(idir, :, :)
        call dgtsv(n, nrhs, dl_plus, d_plus, du_plus, b_plus, ldb, info_fd)
        if (info_fd /= 0) then
          write (*, *) 'SKIP: perturbed + solve failed, info = ', info_fd
          stop 0
        end if

        dl_minus = dl_orig - h * dldl_orig(idir, :)
        d_minus = d_orig - h * dd_orig(idir, :)
        du_minus = du_orig - h * dudu_orig(idir, :)
        b_minus = b_orig - h * bd_orig(idir, :, :)
        call dgtsv(n, nrhs, dl_minus, d_minus, du_minus, b_minus, ldb, info_fd)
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
end program test_dgtsv_dv
