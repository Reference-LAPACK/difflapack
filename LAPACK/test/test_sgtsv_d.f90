! Test SGTSV_D vs central FD (reference primal SGTSV).
program test_sgtsv_d
  use lapack_linear_test_helpers, only: lapack_strict_check_sgtsv
  implicit none

  integer, parameter :: n = 5, nrhs = 2, ldb = n
  integer, parameter :: nm1 = n - 1
  integer, parameter :: nm2 = max(1, n - 2)
  real, parameter :: h = 1.0e-4

  integer, parameter :: strict_mat_max_try = 128
  integer :: strict_try
  logical :: strict_ok

  integer :: info, info_fd, i, j
  integer :: ipiv(n), iseed(4)
  real :: rval(1)
  real :: dl(nm1), d(n), du(nm1), du2(nm2)
  real :: dl_orig(nm1), d_orig(n), du_orig(nm1)
  real :: dldl(nm1), dd(n), dudu(nm1)
  real :: dldl_orig(nm1), dd_orig(n), dudu_orig(nm1)
  real :: b(ldb, nrhs), bd(ldb, nrhs)
  real :: b_orig(ldb, nrhs), bd_orig(ldb, nrhs)
  real :: dl_plus(nm1), dl_minus(nm1), d_plus(n), d_minus(n)
  real :: du_plus(nm1), du_minus(nm1)
  real :: b_plus(ldb, nrhs), b_minus(ldb, nrhs)
  real :: x_plus(ldb, nrhs), x_minus(ldb, nrhs)
  real :: max_err, rel_err, central_diff

  external :: sgtsv, sgtsv_d
  interface
    subroutine slarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      real, intent(out) :: x(*)
    end subroutine
  end interface

  write (*, '(1x,a)') '========================================'
  write (*, '(1x,a)') 'Testing SGTSV_D (forward implicit solve)'
  write (*, '(1x,a)') '========================================'

  strict_ok = .false.
  do strict_try = 1, strict_mat_max_try
    iseed = (/2514, MOD(3530+(42 + strict_try - 1)*7, 4096), MOD(4045+(42 + strict_try - 1)*13, 4096), 2*MOD(1056+(42 + strict_try - 1)*19, 2048)+1/)

    do i = 1, n
      d_orig(i) = 3.0e0 * real(n)
    end do
    do i = 1, nm1
      call slarnv(1, iseed, 1, rval)
      dl_orig(i) = (rval(1) * 2.0e0 - 1.0e0) * 0.25e0
      call slarnv(1, iseed, 1, rval)
      du_orig(i) = (rval(1) * 2.0e0 - 1.0e0) * 0.25e0
      d_orig(i) = d_orig(i) + abs(dl_orig(i)) + abs(du_orig(i))
      d_orig(i + 1) = d_orig(i + 1) + abs(dl_orig(i)) + abs(du_orig(i))
    end do

    do j = 1, nrhs
      do i = 1, n
        call slarnv(1, iseed, 1, rval)
        b_orig(i, j) = rval(1) * 2.0e0 - 1.0e0
      end do
    end do

    do i = 1, nm1
      call slarnv(1, iseed, 1, rval)
      dldl_orig(i) = (rval(1) * 2.0e0 - 1.0e0) * 0.08e0
      call slarnv(1, iseed, 1, rval)
      dudu_orig(i) = (rval(1) * 2.0e0 - 1.0e0) * 0.08e0
    end do
    do i = 1, n
      call slarnv(1, iseed, 1, rval)
      dd_orig(i) = (rval(1) * 2.0e0 - 1.0e0) * 0.08e0
    end do

    do j = 1, nrhs
      do i = 1, n
        call slarnv(1, iseed, 1, rval)
        bd_orig(i, j) = rval(1) * 2.0e0 - 1.0e0
      end do
    end do

    strict_ok = lapack_strict_check_sgtsv(n, dl_orig, d_orig, du_orig)
    if (strict_ok) exit
  end do
  if (.not. strict_ok) then
    write (*, *) 'FAIL: strict matrix check (SGTSV) exhausted tries'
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
  call sgtsv_d(n, nrhs, dl, dldl, d, dd, du, dudu, du2, ipiv, b, bd, ldb, info)
  if (info /= 0) then
    write (*, *) 'ERROR: SGTSV_D returned info = ', info
    stop 1
  end if

  max_err = 0.0e0
  do j = 1, nrhs
    do i = 1, n
      dl_plus = dl_orig + h * dldl_orig
      d_plus = d_orig + h * dd_orig
      du_plus = du_orig + h * dudu_orig
      b_plus = b_orig + h * bd_orig
      call sgtsv(n, nrhs, dl_plus, d_plus, du_plus, b_plus, ldb, info_fd)
      if (info_fd /= 0) then
        write (*, *) 'SKIP: perturbed + solve failed, info = ', info_fd
        stop 0
      end if

      dl_minus = dl_orig - h * dldl_orig
      d_minus = d_orig - h * dd_orig
      du_minus = du_orig - h * dudu_orig
      b_minus = b_orig - h * bd_orig
      call sgtsv(n, nrhs, dl_minus, d_minus, du_minus, b_minus, ldb, info_fd)
      if (info_fd /= 0) then
        write (*, *) 'SKIP: perturbed - solve failed, info = ', info_fd
        stop 0
      end if

      x_plus = b_plus
      x_minus = b_minus
      central_diff = (x_plus(i, j) - x_minus(i, j)) / (2.0e0 * h)
      if (abs(bd(i, j)) > 1.0e-6) then
        rel_err = abs(central_diff - bd(i, j)) / abs(bd(i, j))
      else
        rel_err = abs(central_diff - bd(i, j))
      end if
      max_err = max(max_err, rel_err)
      if (rel_err > 2.0e-1) then
        write (*, *) 'FAIL: large rel error at (i,j)=', i, j, ' rel_err=', rel_err
        stop 1
      end if
    end do
  end do

  write (*, '(1x,a,es12.4)') 'Max relative error (dX): ', max_err
  write (*, '(1x,a)') 'All tests completed successfully.'
end program test_sgtsv_d
