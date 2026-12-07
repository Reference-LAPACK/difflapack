! Vector forward test for CGTSV_DV vs central FD.
program test_cgtsv_dv
  use lapack_linear_test_helpers, only: lapack_strict_check_cgtsv
  implicit none

  integer, parameter :: n = 5, nrhs = 2, ldb = n, ndir = 2
  integer, parameter :: nm1 = n - 1
  integer, parameter :: nm2 = max(1, n - 2)
  real, parameter :: h = 1.0e-3

  integer, parameter :: strict_mat_max_try = 128
  integer :: strict_try
  logical :: strict_ok

  integer :: info, info_fd, i, j, idir
  integer :: ipiv(n), iseed(4)
  real :: rr(1), ri(1)

  complex :: dl(nm1), d(n), du(nm1), du2(nm2), b(ldb, nrhs)
  complex :: dl_orig(nm1), d_orig(n), du_orig(nm1), b_orig(ldb, nrhs)
  complex :: dldl(ndir, nm1), dd(ndir, n), dudu(ndir, nm1)
  complex :: dldl_orig(ndir, nm1), dd_orig(ndir, n), dudu_orig(ndir, nm1)
  complex :: bd(ndir, ldb, nrhs), bd_orig(ndir, ldb, nrhs)
  complex :: dl_plus(nm1), dl_minus(nm1), d_plus(n), d_minus(n)
  complex :: du_plus(nm1), du_minus(nm1)
  complex :: b_plus(ldb, nrhs), b_minus(ldb, nrhs)
  complex :: central_diff
  real :: rel_err, max_err

  external :: cgtsv, cgtsv_dv
  interface
    subroutine slarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      real, intent(out) :: x(*)
    end subroutine
  end interface

  strict_ok = .false.
  do strict_try = 1, strict_mat_max_try
    iseed = (/1630, MOD(2561+(42 + strict_try - 1)*7, 4096), MOD(364+(42 + strict_try - 1)*13, 4096), 2*MOD(2009+(42 + strict_try - 1)*19, 2048)+1/)

    do i = 1, n
      d_orig(i) = cmplx(3.0e0 * real(n), 0.0e0, 4)
    end do
    do i = 1, nm1
      call slarnv(1, iseed, 1, rr); call slarnv(1, iseed, 1, ri)
      dl_orig(i) = cmplx((rr(1) * 2.0e0 - 1.0e0) * 0.25e0, (ri(1) * 2.0e0 - 1.0e0) * 0.25e0, 4)
      call slarnv(1, iseed, 1, rr); call slarnv(1, iseed, 1, ri)
      du_orig(i) = cmplx((rr(1) * 2.0e0 - 1.0e0) * 0.25e0, (ri(1) * 2.0e0 - 1.0e0) * 0.25e0, 4)
      d_orig(i) = d_orig(i) + cmplx(abs(dl_orig(i)) + abs(du_orig(i)), 0.0e0, 4)
      d_orig(i + 1) = d_orig(i + 1) + cmplx(abs(dl_orig(i)) + abs(du_orig(i)), 0.0e0, 4)
    end do

    do j = 1, nrhs
      do i = 1, n
        call slarnv(1, iseed, 1, rr); call slarnv(1, iseed, 1, ri)
        b_orig(i, j) = cmplx(rr(1) * 2.0e0 - 1.0e0, ri(1) * 2.0e0 - 1.0e0, 4)
      end do
    end do

    do idir = 1, ndir
      do i = 1, nm1
        call slarnv(1, iseed, 1, rr); call slarnv(1, iseed, 1, ri)
        dldl_orig(idir, i) = cmplx((rr(1) * 2.0e0 - 1.0e0) * 0.08e0, (ri(1) * 2.0e0 - 1.0e0) * 0.08e0, 4)
        call slarnv(1, iseed, 1, rr); call slarnv(1, iseed, 1, ri)
        dudu_orig(idir, i) = cmplx((rr(1) * 2.0e0 - 1.0e0) * 0.08e0, (ri(1) * 2.0e0 - 1.0e0) * 0.08e0, 4)
      end do
      do i = 1, n
        call slarnv(1, iseed, 1, rr); call slarnv(1, iseed, 1, ri)
        dd_orig(idir, i) = cmplx((rr(1) * 2.0e0 - 1.0e0) * 0.08e0, (ri(1) * 2.0e0 - 1.0e0) * 0.08e0, 4)
      end do
      do j = 1, nrhs
        do i = 1, n
          call slarnv(1, iseed, 1, rr); call slarnv(1, iseed, 1, ri)
          bd_orig(idir, i, j) = cmplx(rr(1) * 2.0e0 - 1.0e0, ri(1) * 2.0e0 - 1.0e0, 4)
        end do
      end do
    end do

    strict_ok = lapack_strict_check_cgtsv(n, dl_orig, d_orig, du_orig)
    if (strict_ok) exit
  end do
  if (.not. strict_ok) stop 1

  dl = dl_orig
  d = d_orig
  du = du_orig
  b = b_orig
  dldl = dldl_orig
  dd = dd_orig
  dudu = dudu_orig
  bd = bd_orig
  call cgtsv_dv(n, nrhs, dl, dldl, d, dd, du, dudu, du2, ipiv, b, bd, ldb, info, ndir)
  if (info /= 0) stop 1

  max_err = 0.0e0
  do idir = 1, ndir
    do j = 1, nrhs
      do i = 1, n
        dl_plus = dl_orig + h * dldl_orig(idir, :)
        d_plus = d_orig + h * dd_orig(idir, :)
        du_plus = du_orig + h * dudu_orig(idir, :)
        b_plus = b_orig + h * bd_orig(idir, :, :)
        call cgtsv(n, nrhs, dl_plus, d_plus, du_plus, b_plus, ldb, info_fd)
        if (info_fd /= 0) stop 0

        dl_minus = dl_orig - h * dldl_orig(idir, :)
        d_minus = d_orig - h * dd_orig(idir, :)
        du_minus = du_orig - h * dudu_orig(idir, :)
        b_minus = b_orig - h * bd_orig(idir, :, :)
        call cgtsv(n, nrhs, dl_minus, d_minus, du_minus, b_minus, ldb, info_fd)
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

end program test_cgtsv_dv

