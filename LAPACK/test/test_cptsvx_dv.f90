! Vector forward for CPTSVX_DV.
program test_cptsvx_dv
  use lapack_linear_test_helpers, only: lapack_strict_check_cptsvx
  implicit none

  integer, parameter :: n = 5, nrhs = 2, ldb = n, ldx = n, ndir = 2
  integer, parameter :: nm1 = max(1, n - 1)
  real, parameter :: h = 1.0e-3
  character(len=1), parameter :: fact = 'N'

  integer, parameter :: strict_mat_max_try = 128
  integer :: strict_try, info, info_fd, i, j, idir
  integer :: iseed(4)
  logical :: strict_ok
  real :: rr(1), ri(1), max_err, rel_err
  complex :: central_diff

  real :: d(n), df(n)
  complex :: e(nm1), ef(nm1), b(ldb, nrhs), x(ldx, nrhs)
  real :: dd(ndir, n)
  complex :: de(ndir, nm1), bd(ndir, ldb, nrhs)
  real :: d_orig(n)
  complex :: e_orig(nm1), b_orig(ldb, nrhs)
  real :: dd_orig(ndir, n)
  complex :: de_orig(ndir, nm1), bd_orig(ndir, ldb, nrhs)
  complex :: work(2 * n)
  real :: rwork(n), ferr(nrhs), berr(nrhs), rcond
  real :: d_p(n), d_m(n)
  complex :: e_p(nm1), e_m(nm1), b_p(ldb, nrhs), b_m(ldb, nrhs)
  real :: df_w(n)
  complex :: ef_w(nm1), x_p(ldx, nrhs), x_m(ldx, nrhs)

  external :: cptsvx, cptsvx_dv
  interface
    subroutine slarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      real, intent(out) :: x(*)
    end subroutine
  end interface

  strict_ok = .false.
  do strict_try = 1, strict_mat_max_try
    iseed = (/440, MOD(1769+(42 + strict_try - 1)*7, 4096), MOD(2260+(42 + strict_try - 1)*13, 4096), 2*MOD(1228+(42 + strict_try - 1)*19, 2048)+1/)
    do i = 1, n
      d_orig(i) = 2.0e0 * real(n)
    end do
    do i = 1, nm1
      call slarnv(1, iseed, 1, rr); call slarnv(1, iseed, 1, ri)
      e_orig(i) = cmplx((rr(1) * 2.0e0 - 1.0e0) * 0.2e0, (ri(1) * 2.0e0 - 1.0e0) * 0.2e0, 4)
      d_orig(i) = d_orig(i) + abs(e_orig(i))
      d_orig(i + 1) = d_orig(i + 1) + abs(e_orig(i))
    end do
    do j = 1, nrhs
      do i = 1, n
        call slarnv(1, iseed, 1, rr); call slarnv(1, iseed, 1, ri)
        b_orig(i, j) = cmplx(rr(1) * 2.0e0 - 1.0e0, ri(1) * 2.0e0 - 1.0e0, 4)
      end do
    end do
    do idir = 1, ndir
      do i = 1, n
        call slarnv(1, iseed, 1, rr)
        dd_orig(idir, i) = (rr(1) * 2.0e0 - 1.0e0) * 0.1e0
      end do
      do i = 1, nm1
        call slarnv(1, iseed, 1, rr); call slarnv(1, iseed, 1, ri)
        de_orig(idir, i) = cmplx((rr(1) * 2.0e0 - 1.0e0) * 0.1e0, (ri(1) * 2.0e0 - 1.0e0) * 0.1e0, 4)
      end do
      do j = 1, nrhs
        do i = 1, n
          call slarnv(1, iseed, 1, rr); call slarnv(1, iseed, 1, ri)
          bd_orig(idir, i, j) = cmplx(rr(1) * 2.0e0 - 1.0e0, ri(1) * 2.0e0 - 1.0e0, 4)
        end do
      end do
    end do
    strict_ok = lapack_strict_check_cptsvx(n, d_orig, e_orig)
    if (strict_ok) exit
  end do
  if (.not. strict_ok) stop 1

  d = d_orig
  e = e_orig
  b = b_orig
  dd = dd_orig
  de = de_orig
  bd = bd_orig
  call cptsvx_dv(fact, n, nrhs, d, dd, e, de, df, ef, b, ldb, x, ldx, rcond, ferr, berr, work, rwork, bd, ndir, info)
  if (info /= 0) stop 1

  max_err = 0.0e0
  do idir = 1, ndir
    do j = 1, nrhs
      do i = 1, n
        d_p = d_orig + h * dd_orig(idir, :)
        e_p = e_orig + h * de_orig(idir, :)
        b_p = b_orig + h * bd_orig(idir, :, :)
        call cptsvx(fact, n, nrhs, d_p, e_p, df_w, ef_w, b_p, ldb, x_p, ldx, rcond, ferr, berr, work, rwork, info_fd)
        if (info_fd /= 0) stop 0
        d_m = d_orig - h * dd_orig(idir, :)
        e_m = e_orig - h * de_orig(idir, :)
        b_m = b_orig - h * bd_orig(idir, :, :)
        call cptsvx(fact, n, nrhs, d_m, e_m, df_w, ef_w, b_m, ldb, x_m, ldx, rcond, ferr, berr, work, rwork, info_fd)
        if (info_fd /= 0) stop 0
        central_diff = (x_p(i, j) - x_m(i, j)) / (2.0e0 * h)
        if (abs(bd(idir, i, j)) > 1.0e-6) then
          rel_err = abs(central_diff - bd(idir, i, j)) / abs(bd(idir, i, j))
        else
          rel_err = abs(central_diff - bd(idir, i, j))
        end if
        max_err = max(max_err, rel_err)
        if (rel_err > 2.0e-1) stop 1
      end do
    end do
  end do
  write (*, '(1x,a,es12.4)') 'Max rel err: ', max_err
  write (*, '(1x,a)') 'PASS.'
end program test_cptsvx_dv
