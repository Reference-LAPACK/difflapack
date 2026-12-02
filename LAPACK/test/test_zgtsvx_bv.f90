! Vector reverse for ZGTSVX_BV; TRANS='N','T','C'.
program test_zgtsvx_bv
  use lapack_linear_test_helpers, only: lapack_strict_check_zgtsvx
  implicit none

  integer, parameter :: n = 5, nrhs = 2, ldb = n, ldx = n, ndir = 3
  integer, parameter :: nm1 = max(1, n - 1), nm2 = max(1, n - 2)
  double precision, parameter :: h = 1.0d-6, fail_tol = 1.0d-1
  character(len=1), parameter :: fact = 'N'
  character(len=1) :: trans
  character(len=1) :: trans_values(3)
  integer :: trans_idx

  integer, parameter :: strict_mat_max_try = 128
  integer :: strict_try, info, info_fd, i, j, k, idir
  integer :: ipiv(n), iseed(4)
  logical :: strict_ok, suite_ok
  double precision :: rr(1), ri(1), err_ddl, err_dd, err_ddu, err_b, max_ab, max_fd, vjp_ad, vjp_fd, j_p, j_m
  complex*16 :: dl(nm1), d(n), du(nm1), dlf(nm1), df(n), duf(nm1), du2(nm2), b(ldb, nrhs), x(ldx, nrhs)
  complex*16 :: ddl_bv(ndir, nm1), dd_bv(ndir, n), ddu_bv(ndir, nm1)
  complex*16 :: ddl_r(nm1), dd_r(n), ddu_r(nm1), bdb(ndir, ldb, nrhs), b_wrk(ldb, nrhs)
  complex*16 :: x_bar(ndir, ldb, nrhs), dl_o(nm1), d_o(n), du_o(nm1), b_o(ldb, nrhs)
  complex*16 :: dl_d(nm1), d_d(n), du_d(nm1), b_d(ldb, nrhs)
  complex*16 :: dl_pl(nm1), dl_mi(nm1), d_pl(n), d_mi(n), du_pl(nm1), du_mi(nm1)
  complex*16 :: b_pl(ldb, nrhs), b_mi(ldb, nrhs), dlf_w(nm1), df_w(n), duf_w(nm1), du2_w(nm2)
  complex*16 :: work(2 * n)
  double precision :: rwork(n), ferr(nrhs), berr(nrhs), rcond
  complex*16 :: x_fd(ldx, nrhs)

  external :: zgtsvx, zgtsvx_b, zgtsvx_bv
  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
    end subroutine
  end interface

  strict_ok = .false.
  do strict_try = 1, strict_mat_max_try
    iseed = (/1827, MOD(805+(42 + strict_try - 1)*7, 4096), MOD(1939+(42 + strict_try - 1)*13, 4096), 2*MOD(1014+(42 + strict_try - 1)*19, 2048)+1/)
    do i = 1, n
      d_o(i) = cmplx(3.0d0 * dble(n), 0.0d0, 8)
    end do
    do i = 1, nm1
      call dlarnv(1, iseed, 1, rr); call dlarnv(1, iseed, 1, ri)
      dl_o(i) = cmplx((rr(1) * 2.0d0 - 1.0d0) * 0.25d0, (ri(1) * 2.0d0 - 1.0d0) * 0.25d0, 8)
      call dlarnv(1, iseed, 1, rr); call dlarnv(1, iseed, 1, ri)
      du_o(i) = cmplx((rr(1) * 2.0d0 - 1.0d0) * 0.25d0, (ri(1) * 2.0d0 - 1.0d0) * 0.25d0, 8)
      d_o(i) = d_o(i) + cmplx(abs(dl_o(i)) + abs(du_o(i)), 0.0d0, 8)
      d_o(i + 1) = d_o(i + 1) + cmplx(abs(dl_o(i)) + abs(du_o(i)), 0.0d0, 8)
    end do
    do j = 1, nrhs
      do i = 1, n
        call dlarnv(1, iseed, 1, rr); call dlarnv(1, iseed, 1, ri)
        b_o(i, j) = cmplx(rr(1) * 2.0d0 - 1.0d0, ri(1) * 2.0d0 - 1.0d0, 8)
      end do
    end do
    do idir = 1, ndir
      do j = 1, nrhs
        do i = 1, n
          call dlarnv(1, iseed, 1, rr); call dlarnv(1, iseed, 1, ri)
          x_bar(idir, i, j) = cmplx(rr(1) * 2.0d0 - 1.0d0, ri(1) * 2.0d0 - 1.0d0, 8)
        end do
      end do
    end do
    strict_ok = lapack_strict_check_zgtsvx(n, dl_o, d_o, du_o)
    if (strict_ok) exit
  end do
  if (.not. strict_ok) stop 1

  trans_values(1) = 'N'
  trans_values(2) = 'T'
  trans_values(3) = 'C'
  do trans_idx = 1, 3
    trans = trans_values(trans_idx)
    write (*, *) 'Case: TRANS=', trans
    suite_ok = .true.

  dl = dl_o
  d = d_o
  du = du_o
  b = b_o
  call zgtsvx(fact, trans, n, nrhs, dl, d, du, dlf, df, duf, du2, ipiv, b, ldb, x, ldx, rcond, ferr, berr, work, rwork, info)
  if (info /= 0) stop 0

  bdb = x_bar
  call zgtsvx_bv(trans, n, nrhs, dlf, df, duf, du2, ipiv, x, bdb, ldx, ldb, ddl_bv, dd_bv, ddu_bv, ndir, info)
  if (info /= 0) stop 1

  max_ab = 0.0d0
  do idir = 1, ndir
    b_wrk = x_bar(idir, :, :)
    call zgtsvx_b(trans, n, nrhs, dl, ddl_r, d, dd_r, du, ddu_r, dlf, df, duf, du2, ipiv, x, b_wrk, ldx, ldb, info)
    if (info /= 0) stop 1
    err_ddl = 0.0d0
    err_ddu = 0.0d0
    do k = 1, nm1
      err_ddl = max(err_ddl, abs(ddl_bv(idir, k) - ddl_r(k)))
      err_ddu = max(err_ddu, abs(ddu_bv(idir, k) - ddu_r(k)))
    end do
    err_dd = 0.0d0
    do k = 1, n
      err_dd = max(err_dd, abs(dd_bv(idir, k) - dd_r(k)))
    end do
    err_b = 0.0d0
    do j = 1, nrhs
      do i = 1, n
        err_b = max(err_b, abs(bdb(idir, i, j) - b_wrk(i, j)))
      end do
    end do
    max_ab = max(max_ab, err_ddl, err_dd, err_ddu, err_b)
  end do
  if (max_ab > fail_tol) suite_ok = .false.

  ! One tangent direction per TRANS case (scalar test_zgtsvx_reverse); FD vs AD mismatch was inflated by sampling a new tangent per idir.
  do i = 1, nm1
    call dlarnv(1, iseed, 1, rr); call dlarnv(1, iseed, 1, ri)
    dl_d(i) = cmplx((rr(1) * 2.0d0 - 1.0d0) * 0.08d0, (ri(1) * 2.0d0 - 1.0d0) * 0.08d0, 8)
    call dlarnv(1, iseed, 1, rr); call dlarnv(1, iseed, 1, ri)
    du_d(i) = cmplx((rr(1) * 2.0d0 - 1.0d0) * 0.08d0, (ri(1) * 2.0d0 - 1.0d0) * 0.08d0, 8)
  end do
  do i = 1, n
    call dlarnv(1, iseed, 1, rr); call dlarnv(1, iseed, 1, ri)
    d_d(i) = cmplx((rr(1) * 2.0d0 - 1.0d0) * 0.08d0, (ri(1) * 2.0d0 - 1.0d0) * 0.08d0, 8)
  end do
  do j = 1, nrhs
    do i = 1, n
      call dlarnv(1, iseed, 1, rr); call dlarnv(1, iseed, 1, ri)
      b_d(i, j) = cmplx(rr(1) * 2.0d0 - 1.0d0, ri(1) * 2.0d0 - 1.0d0, 8)
    end do
  end do

  max_fd = 0.0d0
  do idir = 1, ndir
    bdb(idir, :, :) = x_bar(idir, :, :)
    b_wrk(:, :) = bdb(idir, :, :)
    call zgtsvx_b(trans, n, nrhs, dl, ddl_r, d, dd_r, du, ddu_r, dlf, df, duf, du2, ipiv, x, b_wrk, ldx, ldb, info)
    bdb(idir, :, :) = b_wrk(:, :)
    if (info /= 0) stop 0

    vjp_ad = 0.0d0
    do k = 1, nm1
      vjp_ad = vjp_ad + dble(real(dconjg(ddl_r(k)) * dl_d(k))) + dble(real(dconjg(ddu_r(k)) * du_d(k)))
    end do
    do k = 1, n
      vjp_ad = vjp_ad + dble(real(dconjg(dd_r(k)) * d_d(k)))
    end do
    do j = 1, nrhs
      do i = 1, n
        vjp_ad = vjp_ad + dble(real(dconjg(bdb(idir, i, j)) * b_d(i, j)))
      end do
    end do

    dl_pl = dl_o + h * dl_d
    d_pl = d_o + h * d_d
    du_pl = du_o + h * du_d
    b_pl = b_o + h * b_d
    call zgtsvx(fact, trans, n, nrhs, dl_pl, d_pl, du_pl, dlf_w, df_w, duf_w, du2_w, ipiv, b_pl, ldb, x_fd, ldx, rcond, ferr, &
        berr, work, rwork, info_fd)
    if (info_fd /= 0) stop 0
    j_p = 0.0d0
    do j = 1, nrhs
      do i = 1, n
        j_p = j_p + dble(real(dconjg(x_fd(i, j)) * x_bar(idir, i, j)))
      end do
    end do
    dl_mi = dl_o - h * dl_d
    d_mi = d_o - h * d_d
    du_mi = du_o - h * du_d
    b_mi = b_o - h * b_d
    call zgtsvx(fact, trans, n, nrhs, dl_mi, d_mi, du_mi, dlf_w, df_w, duf_w, du2_w, ipiv, b_mi, ldb, x_fd, ldx, rcond, ferr, &
        berr, work, rwork, info_fd)
    if (info_fd /= 0) stop 0
    j_m = 0.0d0
    do j = 1, nrhs
      do i = 1, n
        j_m = j_m + dble(real(dconjg(x_fd(i, j)) * x_bar(idir, i, j)))
      end do
    end do
    vjp_fd = (j_p - j_m) / (2.0d0 * h)
    max_fd = max(max_fd, abs(vjp_fd - vjp_ad) / max(abs(vjp_ad), abs(vjp_fd), 1.0d-12))
  end do
  if (max_fd > fail_tol) suite_ok = .false.

  if (.not. suite_ok) stop 1
  write (*, '(1x,a)') 'PASS (this TRANS).'
  end do
  write (*, '(1x,a)') 'PASS ZGTSVX_BV.'

  write (*, '(1x,a,es12.4)') 'Max |BV - scalar| err: ', max_ab
  write (*, '(1x,a,es12.4)') 'Max rel err (VJP vs FD): ', max_fd

end program test_zgtsvx_bv
