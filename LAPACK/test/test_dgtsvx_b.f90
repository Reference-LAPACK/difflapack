! Reverse test for DGTSVX_B; TRANS='N' and 'T'.
program test_dgtsvx_b
  use lapack_linear_test_helpers, only: lapack_strict_check_dgtsvx
  implicit none

  integer, parameter :: n = 5, nrhs = 2, ldb = n, ldx = n
  integer, parameter :: nm1 = max(1, n - 1), nm2 = max(1, n - 2)
  double precision, parameter :: h = 1.0d-6
  character(len=1), parameter :: fact = 'N'
  character(len=1) :: trans
  character(len=1) :: trans_values(2)
  integer :: trans_idx

  integer, parameter :: strict_mat_max_try = 128
  integer :: strict_try, info, info_fd, i, j, k
  integer :: ipiv(n), iwork(n), iseed(4)
  logical :: strict_ok
  double precision :: rval(1), vjp_ad, vjp_fd, j_p, j_m, rel_err
  double precision :: dl(nm1), d(n), du(nm1), dlf(nm1), df(n), duf(nm1), du2(nm2), b(ldb, nrhs), x(ldx, nrhs)
  double precision :: ddl(nm1), dd(n), ddu(nm1), bdb(ldb, nrhs), x_bar(ldb, nrhs)
  double precision :: dl_o(nm1), d_o(n), du_o(nm1), b_o(ldb, nrhs)
  double precision :: dl_d(nm1), d_d(n), du_d(nm1), b_d(ldb, nrhs)
  double precision :: dl_pl(nm1), dl_mi(nm1), d_pl(n), d_mi(n), du_pl(nm1), du_mi(nm1)
  double precision :: b_pl(ldb, nrhs), b_mi(ldb, nrhs), dlf_w(nm1), df_w(n), duf_w(nm1), du2_w(nm2)
  double precision :: work(3 * n), ferr(nrhs), berr(nrhs), rcond, x_fd(ldx, nrhs)

  external :: dgtsvx, dgtsvx_b
  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
    end subroutine
  end interface

  strict_ok = .false.
  do strict_try = 1, strict_mat_max_try
    iseed = (/1452, MOD(2018+(42 + strict_try - 1)*7, 4096), MOD(1767+(42 + strict_try - 1)*13, 4096), 2*MOD(994+(42 + strict_try - 1)*19, 2048)+1/)
    do i = 1, n
      d_o(i) = 3.0d0 * dble(n)
    end do
    do i = 1, nm1
      call dlarnv(1, iseed, 1, rval)
      dl_o(i) = (rval(1) * 2.0d0 - 1.0d0) * 0.25d0
      call dlarnv(1, iseed, 1, rval)
      du_o(i) = (rval(1) * 2.0d0 - 1.0d0) * 0.25d0
      d_o(i) = d_o(i) + abs(dl_o(i)) + abs(du_o(i))
      d_o(i + 1) = d_o(i + 1) + abs(dl_o(i)) + abs(du_o(i))
    end do
    do j = 1, nrhs
      do i = 1, n
        call dlarnv(1, iseed, 1, rval)
        b_o(i, j) = rval(1) * 2.0d0 - 1.0d0
      end do
    end do
    do i = 1, nm1
      call dlarnv(1, iseed, 1, rval)
      dl_d(i) = (rval(1) * 2.0d0 - 1.0d0) * 0.08d0
      call dlarnv(1, iseed, 1, rval)
      du_d(i) = (rval(1) * 2.0d0 - 1.0d0) * 0.08d0
    end do
    do i = 1, n
      call dlarnv(1, iseed, 1, rval)
      d_d(i) = (rval(1) * 2.0d0 - 1.0d0) * 0.08d0
    end do
    do j = 1, nrhs
      do i = 1, n
        call dlarnv(1, iseed, 1, rval)
        b_d(i, j) = rval(1) * 2.0d0 - 1.0d0
      end do
    end do
    do j = 1, nrhs
      do i = 1, n
        call dlarnv(1, iseed, 1, rval)
        x_bar(i, j) = rval(1) * 2.0d0 - 1.0d0
      end do
    end do
    strict_ok = lapack_strict_check_dgtsvx(n, dl_o, d_o, du_o)
    if (strict_ok) exit
  end do
  if (.not. strict_ok) stop 1

  trans_values(1) = 'N'
  trans_values(2) = 'T'
  do trans_idx = 1, 2
    trans = trans_values(trans_idx)
    write (*, *) 'Case: TRANS=', trans

  dl = dl_o
  d = d_o
  du = du_o
  b = b_o
  call dgtsvx(fact, trans, n, nrhs, dl, d, du, dlf, df, duf, du2, ipiv, b, ldb, x, ldx, rcond, ferr, berr, work, iwork, info)
  if (info /= 0) stop 0

  bdb = x_bar
  call dgtsvx_b(trans, n, nrhs, dl, ddl, d, dd, du, ddu, dlf, df, duf, du2, ipiv, x, bdb, ldx, ldb, info)
  if (info /= 0) stop 0

  vjp_ad = 0.0d0
  do k = 1, nm1
    vjp_ad = vjp_ad + ddl(k) * dl_d(k) + ddu(k) * du_d(k)
  end do
  do k = 1, n
    vjp_ad = vjp_ad + dd(k) * d_d(k)
  end do
  do j = 1, nrhs
    do i = 1, n
      vjp_ad = vjp_ad + bdb(i, j) * b_d(i, j)
    end do
  end do

  dl_pl = dl_o + h * dl_d
  d_pl = d_o + h * d_d
  du_pl = du_o + h * du_d
  b_pl = b_o + h * b_d
  call dgtsvx(fact, trans, n, nrhs, dl_pl, d_pl, du_pl, dlf_w, df_w, duf_w, du2_w, ipiv, b_pl, ldb, x_fd, ldx, rcond, ferr, &
      berr, work, iwork, info_fd)
  if (info_fd /= 0) stop 0
  j_p = 0.0d0
  do j = 1, nrhs
    do i = 1, n
      j_p = j_p + x_fd(i, j) * x_bar(i, j)
    end do
  end do
  dl_mi = dl_o - h * dl_d
  d_mi = d_o - h * d_d
  du_mi = du_o - h * du_d
  b_mi = b_o - h * b_d
  call dgtsvx(fact, trans, n, nrhs, dl_mi, d_mi, du_mi, dlf_w, df_w, duf_w, du2_w, ipiv, b_mi, ldb, x_fd, ldx, rcond, ferr, &
      berr, work, iwork, info_fd)
  if (info_fd /= 0) stop 0
  j_m = 0.0d0
  do j = 1, nrhs
    do i = 1, n
      j_m = j_m + x_fd(i, j) * x_bar(i, j)
    end do
  end do
  vjp_fd = (j_p - j_m) / (2.0d0 * h)
  rel_err = abs(vjp_fd - vjp_ad) / max(abs(vjp_ad), abs(vjp_fd), 1.0d-12)
  write (*, '(1x,a,es12.4)') 'Rel err VJP: ', rel_err
  if (rel_err > 2.0d-2) stop 1
  write (*, '(1x,a)') 'PASS (this TRANS).'
  end do
  write (*, '(1x,a)') 'PASS.'
end program test_dgtsvx_b
