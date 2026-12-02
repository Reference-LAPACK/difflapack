! Vector forward for SGTSVX_DV; TRANS='N' and 'T'.
program test_sgtsvx_dv
  use lapack_linear_test_helpers, only: lapack_strict_check_sgtsvx
  implicit none

  integer, parameter :: n = 5, nrhs = 2, ldb = n, ldx = n, ndir = 2
  integer, parameter :: nm1 = max(1, n - 1), nm2 = max(1, n - 2)
  real, parameter :: h = 1.0e-4
  character(len=1), parameter :: fact = 'N'
  character(len=1) :: trans
  character(len=1) :: trans_values(2)
  integer :: trans_idx

  integer, parameter :: strict_mat_max_try = 128
  integer :: strict_try, info, info_fd, i, j, idir
  integer :: ipiv(n), iwork(n), iseed(4)
  logical :: strict_ok
  real :: rval(1), max_err, rel_err, central_diff
  real :: dl(nm1), d(n), du(nm1), dlf(nm1), df(n), duf(nm1), du2(nm2)
  real :: dldl(ndir, nm1), dd(ndir, n), dudu(ndir, nm1), b(ldb, nrhs), x(ldx, nrhs), bd(ndir, ldb, nrhs)
  real :: dl_orig(nm1), d_orig(n), du_orig(nm1), b_orig(ldb, nrhs)
  real :: dldlo(ndir, nm1), ddo(ndir, n), duduo(ndir, nm1), bdo(ndir, ldb, nrhs)
  real :: work(3 * n), ferr(nrhs), berr(nrhs), rcond
  real :: dl_p(nm1), dl_m(nm1), d_p(n), d_m(n), du_p(nm1), du_m(nm1)
  real :: b_p(ldb, nrhs), b_m(ldb, nrhs), dlf_w(nm1), df_w(n), duf_w(nm1), du2_w(nm2)
  real :: x_p(ldx, nrhs), x_m(ldx, nrhs)

  external :: sgtsvx, sgtsvx_dv
  interface
    subroutine slarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      real, intent(out) :: x(*)
    end subroutine
  end interface

  strict_ok = .false.
  do strict_try = 1, strict_mat_max_try
    iseed = (/3262, MOD(533+(42 + strict_try - 1)*7, 4096), MOD(2192+(42 + strict_try - 1)*13, 4096), 2*MOD(394+(42 + strict_try - 1)*19, 2048)+1/)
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
    do idir = 1, ndir
      do i = 1, nm1
        call slarnv(1, iseed, 1, rval)
        dldlo(idir, i) = (rval(1) * 2.0e0 - 1.0e0) * 0.08e0
        call slarnv(1, iseed, 1, rval)
        duduo(idir, i) = (rval(1) * 2.0e0 - 1.0e0) * 0.08e0
      end do
      do i = 1, n
        call slarnv(1, iseed, 1, rval)
        ddo(idir, i) = (rval(1) * 2.0e0 - 1.0e0) * 0.08e0
      end do
      do j = 1, nrhs
        do i = 1, n
          call slarnv(1, iseed, 1, rval)
          bdo(idir, i, j) = rval(1) * 2.0e0 - 1.0e0
        end do
      end do
    end do
    strict_ok = lapack_strict_check_sgtsvx(n, dl_orig, d_orig, du_orig)
    if (strict_ok) exit
  end do
  if (.not. strict_ok) stop 1

  trans_values(1) = 'N'
  trans_values(2) = 'T'
  do trans_idx = 1, 2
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
  call sgtsvx_dv(fact, trans, n, nrhs, dl, d, du, dlf, df, duf, du2, ipiv, dldl, dd, dudu, b, ldb, x, ldx, rcond, ferr, &
      berr, work, iwork, bd, ndir, info)
  if (info /= 0) stop 1

  max_err = 0.0e0
  do idir = 1, ndir
    do j = 1, nrhs
      do i = 1, n
        dl_p = dl_orig + h * dldlo(idir, :)
        d_p = d_orig + h * ddo(idir, :)
        du_p = du_orig + h * duduo(idir, :)
        b_p = b_orig + h * bdo(idir, :, :)
        call sgtsvx(fact, trans, n, nrhs, dl_p, d_p, du_p, dlf_w, df_w, duf_w, du2_w, ipiv, b_p, ldb, x_p, ldx, rcond, ferr, &
            berr, work, iwork, info_fd)
        if (info_fd /= 0) stop 0
        dl_m = dl_orig - h * dldlo(idir, :)
        d_m = d_orig - h * ddo(idir, :)
        du_m = du_orig - h * duduo(idir, :)
        b_m = b_orig - h * bdo(idir, :, :)
        call sgtsvx(fact, trans, n, nrhs, dl_m, d_m, du_m, dlf_w, df_w, duf_w, du2_w, ipiv, b_m, ldb, x_m, ldx, rcond, ferr, &
            berr, work, iwork, info_fd)
        if (info_fd /= 0) stop 0
        central_diff = (x_p(i, j) - x_m(i, j)) / (2.0e0 * h)
        if (abs(bd(idir, i, j)) > 1.0e-10) then
          rel_err = abs(central_diff - bd(idir, i, j)) / abs(bd(idir, i, j))
        else
          rel_err = abs(central_diff - bd(idir, i, j))
        end if
        max_err = max(max_err, rel_err)
        if (rel_err > 5.0e-2) stop 1
      end do
    end do
  end do
  write (*, '(1x,a,es12.4)') 'Max rel err: ', max_err
  end do
  write (*, '(1x,a)') 'PASS.'
end program test_sgtsvx_dv
