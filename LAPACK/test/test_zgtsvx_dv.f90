! Vector forward for ZGTSVX_DV (primal uses WORK, RWORK); TRANS='N','T','C'.
program test_zgtsvx_dv
  use lapack_linear_test_helpers, only: lapack_strict_check_zgtsvx
  implicit none

  integer, parameter :: n = 5, nrhs = 2, ldb = n, ldx = n, ndir = 2
  integer, parameter :: nm1 = max(1, n - 1), nm2 = max(1, n - 2)
  double precision, parameter :: h = 1.0d-6
  character(len=1), parameter :: fact = 'N'
  character(len=1) :: trans
  character(len=1) :: trans_values(3)
  integer :: trans_idx

  integer, parameter :: strict_mat_max_try = 128
  integer :: strict_try, info, info_fd, i, j, idir
  integer :: ipiv(n), iseed(4)
  logical :: strict_ok
  double precision :: rr(1), ri(1), max_err, rel_err
  complex*16 :: dl(nm1), d(n), du(nm1), dlf(nm1), df(n), duf(nm1), du2(nm2)
  complex*16 :: dldl(ndir, nm1), dd(ndir, n), dudu(ndir, nm1), b(ldb, nrhs), x(ldx, nrhs), bd(ndir, ldb, nrhs)
  complex*16 :: dl_orig(nm1), d_orig(n), du_orig(nm1), b_orig(ldb, nrhs)
  complex*16 :: dldlo(ndir, nm1), ddo(ndir, n), duduo(ndir, nm1), bdo(ndir, ldb, nrhs)
  complex*16 :: work(2 * n)
  double precision :: rwork(n), ferr(nrhs), berr(nrhs), rcond
  complex*16 :: dl_p(nm1), dl_m(nm1), d_p(n), d_m(n), du_p(nm1), du_m(nm1)
  complex*16 :: b_p(ldb, nrhs), b_m(ldb, nrhs), dlf_w(nm1), df_w(n), duf_w(nm1), du2_w(nm2)
  complex*16 :: x_p(ldx, nrhs), x_m(ldx, nrhs)
  complex*16 :: central_diff

  external :: zgtsvx, zgtsvx_dv
  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
    end subroutine
  end interface

  strict_ok = .false.
  do strict_try = 1, strict_mat_max_try
    iseed = (/2119, MOD(614+(42 + strict_try - 1)*7, 4096), MOD(2531+(42 + strict_try - 1)*13, 4096), 2*MOD(324+(42 + strict_try - 1)*19, 2048)+1/)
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
        dldlo(idir, i) = cmplx((rr(1) * 2.0d0 - 1.0d0) * 0.08d0, (ri(1) * 2.0d0 - 1.0d0) * 0.08d0, 8)
        call dlarnv(1, iseed, 1, rr); call dlarnv(1, iseed, 1, ri)
        duduo(idir, i) = cmplx((rr(1) * 2.0d0 - 1.0d0) * 0.08d0, (ri(1) * 2.0d0 - 1.0d0) * 0.08d0, 8)
      end do
      do i = 1, n
        call dlarnv(1, iseed, 1, rr); call dlarnv(1, iseed, 1, ri)
        ddo(idir, i) = cmplx((rr(1) * 2.0d0 - 1.0d0) * 0.08d0, (ri(1) * 2.0d0 - 1.0d0) * 0.08d0, 8)
      end do
      do j = 1, nrhs
        do i = 1, n
          call dlarnv(1, iseed, 1, rr); call dlarnv(1, iseed, 1, ri)
          bdo(idir, i, j) = cmplx(rr(1) * 2.0d0 - 1.0d0, ri(1) * 2.0d0 - 1.0d0, 8)
        end do
      end do
    end do
    strict_ok = lapack_strict_check_zgtsvx(n, dl_orig, d_orig, du_orig)
    if (strict_ok) exit
  end do
  if (.not. strict_ok) stop 1

  trans_values(1) = 'N'
  trans_values(2) = 'T'
  trans_values(3) = 'C'
  do trans_idx = 1, 3
    trans = trans_values(trans_idx)
    write (*, *) 'Case: TRANS=', trans

  dl = dl_orig
  d = d_orig
  du = du_orig
  b = b_orig
  dldl = dldlo
  dd = ddo
  dudu = duduo
  bd = bdo
  call zgtsvx_dv(fact, trans, n, nrhs, dl, d, du, dlf, df, duf, du2, ipiv, dldl, dd, dudu, b, ldb, x, ldx, rcond, ferr, &
      berr, work, rwork, bd, ndir, info)
  if (info /= 0) stop 1

  max_err = 0.0d0
  do idir = 1, ndir
    do j = 1, nrhs
      do i = 1, n
        dl_p = dl_orig + h * dldlo(idir, :)
        d_p = d_orig + h * ddo(idir, :)
        du_p = du_orig + h * duduo(idir, :)
        b_p = b_orig + h * bdo(idir, :, :)
        call zgtsvx(fact, trans, n, nrhs, dl_p, d_p, du_p, dlf_w, df_w, duf_w, du2_w, ipiv, b_p, ldb, x_p, ldx, rcond, ferr, &
            berr, work, rwork, info_fd)
        if (info_fd /= 0) stop 0
        dl_m = dl_orig - h * dldlo(idir, :)
        d_m = d_orig - h * ddo(idir, :)
        du_m = du_orig - h * duduo(idir, :)
        b_m = b_orig - h * bdo(idir, :, :)
        call zgtsvx(fact, trans, n, nrhs, dl_m, d_m, du_m, dlf_w, df_w, duf_w, du2_w, ipiv, b_m, ldb, x_m, ldx, rcond, ferr, &
            berr, work, rwork, info_fd)
        if (info_fd /= 0) stop 0
        central_diff = (x_p(i, j) - x_m(i, j)) / (2.0d0 * h)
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
  end do
  write (*, '(1x,a)') 'PASS.'
end program test_zgtsvx_dv
