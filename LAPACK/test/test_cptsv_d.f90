! Test CPTSV_D vs central FD (Hermitian SPD tridiagonal: D real, E complex).
program test_cptsv_d
  use lapack_linear_test_helpers, only: lapack_strict_check_cptsv
  implicit none

  integer, parameter :: n = 5, nrhs = 2, ldb = n
  integer, parameter :: nm1 = n - 1
  real, parameter :: h = 1.0e-3

  integer, parameter :: strict_mat_max_try = 128
  integer :: strict_try
  logical :: strict_ok

  integer :: info, info_fd, i, j
  integer :: iseed(4)
  real :: rr(1), ri(1)

  real :: d(n), dd(n)
  complex :: e(nm1), de(nm1)
  real :: d_orig(n), dd_orig(n)
  complex :: e_orig(nm1), de_orig(nm1)
  complex :: b(ldb, nrhs), bd(ldb, nrhs)
  complex :: b_orig(ldb, nrhs), bd_orig(ldb, nrhs)
  real :: d_plus(n), d_minus(n)
  complex :: e_plus(nm1), e_minus(nm1)
  complex :: b_plus(ldb, nrhs), b_minus(ldb, nrhs)
  complex :: x_plus(ldb, nrhs), x_minus(ldb, nrhs)
  complex :: central_diff
  real :: max_err, rel_err

  external :: cptsv, cptsv_d
  interface
    subroutine slarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      real, intent(out) :: x(*)
    end subroutine
  end interface

  strict_ok = .false.
  do strict_try = 1, strict_mat_max_try
    iseed = (/108, MOD(3959+(42 + strict_try - 1)*7, 4096), MOD(2298+(42 + strict_try - 1)*13, 4096), 2*MOD(1535+(42 + strict_try - 1)*19, 2048)+1/)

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

    do i = 1, n
      call slarnv(1, iseed, 1, rr)
      dd_orig(i) = (rr(1) * 2.0e0 - 1.0e0) * 0.1e0
    end do
    do i = 1, nm1
      call slarnv(1, iseed, 1, rr); call slarnv(1, iseed, 1, ri)
      de_orig(i) = cmplx((rr(1) * 2.0e0 - 1.0e0) * 0.1e0, (ri(1) * 2.0e0 - 1.0e0) * 0.1e0, 4)
    end do

    do j = 1, nrhs
      do i = 1, n
        call slarnv(1, iseed, 1, rr); call slarnv(1, iseed, 1, ri)
        bd_orig(i, j) = cmplx(rr(1) * 2.0e0 - 1.0e0, ri(1) * 2.0e0 - 1.0e0, 4)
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
  call cptsv_d(n, nrhs, d, dd, e, de, b, bd, ldb, info)
  if (info /= 0) stop 1

  max_err = 0.0e0
  do j = 1, nrhs
    do i = 1, n
      d_plus = d_orig + h * dd_orig
      e_plus = e_orig + h * de_orig
      b_plus = b_orig + h * bd_orig
      call cptsv(n, nrhs, d_plus, e_plus, b_plus, ldb, info_fd)
      if (info_fd /= 0) stop 0

      d_minus = d_orig - h * dd_orig
      e_minus = e_orig - h * de_orig
      b_minus = b_orig - h * bd_orig
      call cptsv(n, nrhs, d_minus, e_minus, b_minus, ldb, info_fd)
      if (info_fd /= 0) stop 0

      x_plus = b_plus
      x_minus = b_minus
      central_diff = (x_plus(i, j) - x_minus(i, j)) / (2.0e0 * h)
      if (abs(bd(i, j)) > 1.0e-6) then
        rel_err = abs(central_diff - bd(i, j)) / abs(bd(i, j))
      else
        rel_err = abs(central_diff - bd(i, j))
      end if
      max_err = max(max_err, rel_err)
      if (rel_err > 2.0e-1) stop 1
    end do
  end do

  write (*, '(1x,a,es12.4)') 'Max rel err: ', max_err

end program test_cptsv_d

