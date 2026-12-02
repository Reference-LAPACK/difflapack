! Vector forward test for CPTSV_DV vs central FD.
program test_cptsv_dv
  use lapack_linear_test_helpers, only: lapack_strict_check_cptsv
  implicit none

  integer, parameter :: n = 5, nrhs = 2, ldb = n, ndir = 2
  integer, parameter :: nm1 = n - 1
  real, parameter :: h = 1.0e-4

  integer, parameter :: strict_mat_max_try = 128
  integer :: strict_try
  logical :: strict_ok

  integer :: info, info_fd, i, j, idir
  integer :: iseed(4)
  real :: rr(1), ri(1)

  real :: d(n), dd(ndir, n), d_orig(n)
  real :: dd_orig(ndir, n), d_plus(n), d_minus(n)
  complex :: e(nm1), b(ldb, nrhs), e_orig(nm1), b_orig(ldb, nrhs)
  complex :: de(ndir, nm1), bd(ndir, ldb, nrhs)
  complex :: de_orig(ndir, nm1), bd_orig(ndir, ldb, nrhs)
  complex :: e_plus(nm1), e_minus(nm1), b_plus(ldb, nrhs), b_minus(ldb, nrhs)
  complex :: central_diff
  real :: rel_err, max_err

  external :: cptsv, cptsv_dv
  interface
    subroutine slarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      real, intent(out) :: x(*)
    end subroutine
  end interface

  strict_ok = .false.
  do strict_try = 1, strict_mat_max_try
    iseed = (/3661, MOD(1037+(42 + strict_try - 1)*7, 4096), MOD(1406+(42 + strict_try - 1)*13, 4096), 2*MOD(730+(42 + strict_try - 1)*19, 2048)+1/)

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

    strict_ok = lapack_strict_check_cptsv(n, d_orig, e_orig)
    if (strict_ok) exit
  end do
  if (.not. strict_ok) stop 1

  d = d_orig
  e = e_orig
  b = b_orig
  dd = dd_orig
  de = de_orig
  bd = bd_orig
  call cptsv_dv(n, nrhs, d, dd, e, de, b, bd, ldb, info, ndir)
  if (info /= 0) stop 1

  max_err = 0.0e0
  do idir = 1, ndir
    do j = 1, nrhs
      do i = 1, n
        d_plus = d_orig + h * dd_orig(idir, :)
        e_plus = e_orig + h * de_orig(idir, :)
        b_plus = b_orig + h * bd_orig(idir, :, :)
        call cptsv(n, nrhs, d_plus, e_plus, b_plus, ldb, info_fd)
        if (info_fd /= 0) stop 0

        d_minus = d_orig - h * dd_orig(idir, :)
        e_minus = e_orig - h * de_orig(idir, :)
        b_minus = b_orig - h * bd_orig(idir, :, :)
        call cptsv(n, nrhs, d_minus, e_minus, b_minus, ldb, info_fd)
        if (info_fd /= 0) stop 0

        central_diff = (b_plus(i, j) - b_minus(i, j)) / (2.0e0 * h)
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

end program test_cptsv_dv

