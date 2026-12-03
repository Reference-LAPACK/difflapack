! Vector forward test for ZGTSV_DV vs central FD.
program test_zgtsv_dv
  use lapack_linear_test_helpers, only: lapack_strict_check_zgtsv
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
  double precision :: rr(1), ri(1)

  complex*16 :: dl(nm1), d(n), du(nm1), du2(nm2), b(ldb, nrhs)
  complex*16 :: dl_orig(nm1), d_orig(n), du_orig(nm1), b_orig(ldb, nrhs)
  complex*16 :: dldl(ndir, nm1), dd(ndir, n), dudu(ndir, nm1)
  complex*16 :: dldl_orig(ndir, nm1), dd_orig(ndir, n), dudu_orig(ndir, nm1)
  complex*16 :: bd(ndir, ldb, nrhs), bd_orig(ndir, ldb, nrhs)
  complex*16 :: dl_plus(nm1), dl_minus(nm1), d_plus(n), d_minus(n)
  complex*16 :: du_plus(nm1), du_minus(nm1)
  complex*16 :: b_plus(ldb, nrhs), b_minus(ldb, nrhs)
  complex*16 :: central_diff
  double precision :: rel_err, max_err

  external :: zgtsv, zgtsv_dv
  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
    end subroutine
  end interface

  strict_ok = .false.
  do strict_try = 1, strict_mat_max_try
    iseed = (/1901, MOD(1763+(42 + strict_try - 1)*7, 4096), MOD(684+(42 + strict_try - 1)*13, 4096), 2*MOD(1862+(42 + strict_try - 1)*19, 2048)+1/)

    do i = 1, n
      d_orig(i) = cmplx(3.0d0 * dble(n), 0.0d0, 8)
    end do
    do i = 1, nm1
      call dlarnv(1, iseed, 1, rr); call dlarnv(1, iseed, 1, ri)
      dl_orig(i) = cmplx((rr(1) * 2.0d0 - 1.0d0) * 0.25d0, (ri(1) * 2.0d0 - 1.0d0) * 0.25d0, 8)
      call dlarnv(1, iseed, 1, rr); call dlarnv(1, iseed, 1, ri)
      du_orig(i) = cmplx((rr(1) * 2.0d0 - 1.0d0) * 0.25d0, (ri(1) * 2.0d0 - 1.0d0) * 0.25d0, 8)
      d_orig(i) = d_orig(i) + cmplx(abs(dl_orig(i)) + abs(du_orig(i)), 0.0d0, 8)
      d_orig(i + 1) = d_orig(i + 1) + cmplx(abs(dl_orig(i)) + abs(du_orig(i)), 0.0d0, 8)
    end do

    do j = 1, nrhs
      do i = 1, n
        call dlarnv(1, iseed, 1, rr); call dlarnv(1, iseed, 1, ri)
        b_orig(i, j) = cmplx(rr(1) * 2.0d0 - 1.0d0, ri(1) * 2.0d0 - 1.0d0, 8)
      end do
    end do

    do idir = 1, ndir
      do i = 1, nm1
        call dlarnv(1, iseed, 1, rr); call dlarnv(1, iseed, 1, ri)
        dldl_orig(idir, i) = cmplx((rr(1) * 2.0d0 - 1.0d0) * 0.08d0, (ri(1) * 2.0d0 - 1.0d0) * 0.08d0, 8)
        call dlarnv(1, iseed, 1, rr); call dlarnv(1, iseed, 1, ri)
        dudu_orig(idir, i) = cmplx((rr(1) * 2.0d0 - 1.0d0) * 0.08d0, (ri(1) * 2.0d0 - 1.0d0) * 0.08d0, 8)
      end do
      do i = 1, n
        call dlarnv(1, iseed, 1, rr); call dlarnv(1, iseed, 1, ri)
        dd_orig(idir, i) = cmplx((rr(1) * 2.0d0 - 1.0d0) * 0.08d0, (ri(1) * 2.0d0 - 1.0d0) * 0.08d0, 8)
      end do
      do j = 1, nrhs
        do i = 1, n
          call dlarnv(1, iseed, 1, rr); call dlarnv(1, iseed, 1, ri)
          bd_orig(idir, i, j) = cmplx(rr(1) * 2.0d0 - 1.0d0, ri(1) * 2.0d0 - 1.0d0, 8)
        end do
      end do
    end do

    strict_ok = lapack_strict_check_zgtsv(n, dl_orig, d_orig, du_orig)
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
  call zgtsv_dv(n, nrhs, dl, dldl, d, dd, du, dudu, du2, ipiv, b, bd, ldb, info, ndir)
  if (info /= 0) stop 1

  max_err = 0.0d0
  do idir = 1, ndir
    do j = 1, nrhs
      do i = 1, n
        dl_plus = dl_orig + h * dldl_orig(idir, :)
        d_plus = d_orig + h * dd_orig(idir, :)
        du_plus = du_orig + h * dudu_orig(idir, :)
        b_plus = b_orig + h * bd_orig(idir, :, :)
        call zgtsv(n, nrhs, dl_plus, d_plus, du_plus, b_plus, ldb, info_fd)
        if (info_fd /= 0) stop 0

        dl_minus = dl_orig - h * dldl_orig(idir, :)
        d_minus = d_orig - h * dd_orig(idir, :)
        du_minus = du_orig - h * dudu_orig(idir, :)
        b_minus = b_orig - h * bd_orig(idir, :, :)
        call zgtsv(n, nrhs, dl_minus, d_minus, du_minus, b_minus, ldb, info_fd)
        if (info_fd /= 0) stop 0

        central_diff = (b_plus(i, j) - b_minus(i, j)) / (2.0d0 * h)
        if (abs(bd(idir, i, j)) > 1.0d-10) then
          rel_err = abs(central_diff - bd(idir, i, j)) / abs(bd(idir, i, j))
        else
          rel_err = abs(central_diff - bd(idir, i, j))
        end if
        max_err = max(max_err, rel_err)
        if (rel_err > 5.0d-3) stop 1
      end do
    end do
  end do

  write (*, '(1x,a,es12.4)') 'Max rel err: ', max_err

end program test_zgtsv_dv

