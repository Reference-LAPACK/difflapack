! Test SGTSVX_D vs central FD (FACT='N'; TRANS='N' and 'T').
program test_sgtsvx_d
  use lapack_linear_test_helpers, only: lapack_strict_check_sgtsvx
  implicit none

  integer, parameter :: n = 5, nrhs = 2, ldb = n, ldx = n
  integer, parameter :: nm1 = max(1, n - 1), nm2 = max(1, n - 2)
  real, parameter :: h = 1.0e-4
  character(len=1), parameter :: fact = 'N'
  character(len=1) :: trans
  character(len=1) :: trans_values(2)
  integer :: trans_idx

  integer, parameter :: strict_mat_max_try = 128
  integer :: strict_try
  logical :: strict_ok

  integer :: info, info_fd, i, j
  integer :: ipiv(n), iwork(n), iseed(4)
  real :: rval(1)
  real :: dl(nm1), d(n), du(nm1), dlf(nm1), df(n), duf(nm1), du2(nm2)
  real :: dldl(nm1), dd(n), dudu(nm1), b(ldb, nrhs), x(ldx, nrhs), bd(ldb, nrhs)
  real :: dl_orig(nm1), d_orig(n), du_orig(nm1), b_orig(ldb, nrhs)
  real :: dldl_orig(nm1), dd_orig(n), dudu_orig(nm1), bd_orig(ldb, nrhs)
  real :: work(3 * n), ferr(nrhs), berr(nrhs), rcond
  real :: dl_plus(nm1), dl_minus(nm1), d_plus(n), d_minus(n), du_plus(nm1), du_minus(nm1)
  real :: b_plus(ldb, nrhs), b_minus(ldb, nrhs)
  real :: dlf_w(nm1), df_w(n), duf_w(nm1), du2_w(nm2)
  real :: x_plus(ldx, nrhs), x_minus(ldx, nrhs)
  real :: max_err, rel_err, central_diff

  external :: sgtsvx, sgtsvx_d
  interface
    subroutine slarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      real, intent(out) :: x(*)
    end subroutine
  end interface

  write (*, '(1x,a)') '========================================'
  write (*, '(1x,a)') 'Testing SGTSVX_D (forward)'
  write (*, '(1x,a)') '========================================'

  trans_values(1) = 'N'
  trans_values(2) = 'T'

  strict_ok = .false.
  do strict_try = 1, strict_mat_max_try
    iseed = (/2985, MOD(3727+(42 + strict_try - 1)*7, 4096), MOD(2565+(42 + strict_try - 1)*13, 4096), 2*MOD(678+(42 + strict_try - 1)*19, 2048)+1/)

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

    strict_ok = lapack_strict_check_sgtsvx(n, dl_orig, d_orig, du_orig)
    if (strict_ok) exit
  end do
  if (.not. strict_ok) then
    write (*, *) 'FAIL: strict matrix check (SGTSVX) exhausted tries'
    stop 1
  end if

  do trans_idx = 1, 2
    trans = trans_values(trans_idx)
    write (*, *) 'Case: TRANS=', trans

    dl = dl_orig
    d = d_orig
    du = du_orig
    b = b_orig
    call sgtsvx(fact, trans, n, nrhs, dl, d, du, dlf, df, duf, du2, ipiv, b, ldb, x, ldx, rcond, ferr, berr, &
        work, iwork, info)
    if (info /= 0) then
      write (*, *) 'ERROR: SGTSVX returned info = ', info
      stop 1
    end if

    dldl = dldl_orig
    dd = dd_orig
    dudu = dudu_orig
    bd = bd_orig
    call sgtsvx_d(trans, n, nrhs, dl, dldl, d, dd, du, dudu, dlf, df, duf, du2, ipiv, x, ldx, bd, ldb, info)
    if (info /= 0) then
      write (*, *) 'ERROR: SGTSVX_D returned info = ', info
      stop 1
    end if

    max_err = 0.0e0
    do j = 1, nrhs
      do i = 1, n
        dl_plus = dl_orig + h * dldl_orig
        d_plus = d_orig + h * dd_orig
        du_plus = du_orig + h * dudu_orig
        b_plus = b_orig + h * bd_orig
        call sgtsvx(fact, trans, n, nrhs, dl_plus, d_plus, du_plus, dlf_w, df_w, duf_w, du2_w, ipiv, b_plus, ldb, &
            x_plus, ldx, rcond, ferr, berr, work, iwork, info_fd)
        if (info_fd /= 0) then
          write (*, *) 'SKIP: SGTSVX (+h) info = ', info_fd
          stop 0
        end if

        dl_minus = dl_orig - h * dldl_orig
        d_minus = d_orig - h * dd_orig
        du_minus = du_orig - h * dudu_orig
        b_minus = b_orig - h * bd_orig
        call sgtsvx(fact, trans, n, nrhs, dl_minus, d_minus, du_minus, dlf_w, df_w, duf_w, du2_w, ipiv, b_minus, ldb, &
            x_minus, ldx, rcond, ferr, berr, work, iwork, info_fd)
        if (info_fd /= 0) then
          write (*, *) 'SKIP: SGTSVX (-h) info = ', info_fd
          stop 0
        end if

        central_diff = (x_plus(i, j) - x_minus(i, j)) / (2.0e0 * h)
        if (abs(bd(i, j)) > 1.0e-10) then
          rel_err = abs(central_diff - bd(i, j)) / abs(bd(i, j))
        else
          rel_err = abs(central_diff - bd(i, j))
        end if
        max_err = max(max_err, rel_err)
        if (rel_err > 5.0e-2) then
          write (*, *) 'FAIL: rel_err at TRANS,(i,j)=', trans, i, j, rel_err
          stop 1
        end if
      end do
    end do

    write (*, '(1x,a,es12.4)') 'Max relative error (dX): ', max_err
  end do

  write (*, '(1x,a)') 'All tests completed successfully.'
end program test_sgtsvx_d
