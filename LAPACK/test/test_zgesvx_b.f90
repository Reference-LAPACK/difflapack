! Scalar reverse test for ZGESVX_B vs FD (FACT='N'; TRANS='N' and 'C').
program test_zgesvx_b
  use lapack_linear_test_helpers, only: lapack_strict_check_zgesvx
  implicit none

  integer, parameter :: n = 5, nrhs = 2, lda = n, ldaf = n, ldx = n, ldb = n
  double precision, parameter :: h = 1.0d-6
  character(len=1), parameter :: fact = 'N'
  character(len=1) :: trans
  character(len=1) :: trans_values(2)
  integer :: trans_idx

  integer, parameter :: strict_mat_max_try = 128
  integer :: strict_try
  logical :: strict_ok

  integer :: info, info_fd, i, j
  integer :: ipiv(n), iseed(4)
  double precision :: rwork(2 * n)
  double precision :: rr(1), ri(1)
  double complex :: a(lda, n), af(ldaf, n), b(ldb, nrhs), x(ldx, nrhs)
  double complex :: adb(lda, n), bdb(ldb, nrhs), x_bar(ldb, nrhs)
  double complex :: a_orig(lda, n), b_orig(ldb, nrhs)
  double complex :: a_dir(lda, n), b_dir(ldb, nrhs)
  double complex :: a_plus(lda, n), a_minus(lda, n), b_plus(ldb, nrhs), b_minus(ldb, nrhs)
  double complex :: work(2 * n)
  double precision :: r(n), c(n), ferr(nrhs), berr(nrhs), rcond
  double complex :: af_w(ldaf, n), x_fd(ldx, nrhs)
  character(len=1) :: equed
  double precision :: vjp_ad, vjp_fd, j_plus, j_minus, abs_err, abs_ref, rel_err
  logical :: bad

  external :: zgesvx, zgesvx_b
  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
    end subroutine
  end interface

  write (*, '(1x,a)') '========================================'
  write (*, '(1x,a)') 'Testing ZGESVX_B'
  write (*, '(1x,a)') '========================================'

  trans_values(1) = 'N'
  trans_values(2) = 'C'

  strict_ok = .false.
  do strict_try = 1, strict_mat_max_try
    iseed = (/3633, MOD(2875+(42 + strict_try - 1)*7, 4096), MOD(3678+(42 + strict_try - 1)*13, 4096), 2*MOD(487+(42 + strict_try - 1)*19, 2048)+1/)
    do j = 1, n
      do i = 1, n
        call dlarnv(1, iseed, 1, rr)
        call dlarnv(1, iseed, 1, ri)
        a_orig(i, j) = dcmplx((rr(1) * 2.0d0 - 1.0d0) * 0.3d0, (ri(1) * 2.0d0 - 1.0d0) * 0.3d0)
      end do
      a_orig(j, j) = a_orig(j, j) + dcmplx(dble(n), 0.0d0)
    end do
    do j = 1, nrhs
      do i = 1, n
        call dlarnv(1, iseed, 1, rr)
        call dlarnv(1, iseed, 1, ri)
        b_orig(i, j) = dcmplx(rr(1) * 2.0d0 - 1.0d0, ri(1) * 2.0d0 - 1.0d0)
      end do
    end do
    do j = 1, n
      do i = 1, n
        call dlarnv(1, iseed, 1, rr)
        call dlarnv(1, iseed, 1, ri)
        a_dir(i, j) = dcmplx(rr(1) * 2.0d0 - 1.0d0, ri(1) * 2.0d0 - 1.0d0)
      end do
    end do
    do j = 1, nrhs
      do i = 1, n
        call dlarnv(1, iseed, 1, rr)
        call dlarnv(1, iseed, 1, ri)
        b_dir(i, j) = dcmplx(rr(1) * 2.0d0 - 1.0d0, ri(1) * 2.0d0 - 1.0d0)
      end do
    end do
    do j = 1, nrhs
      do i = 1, n
        call dlarnv(1, iseed, 1, rr)
        call dlarnv(1, iseed, 1, ri)
        x_bar(i, j) = dcmplx(rr(1) * 2.0d0 - 1.0d0, ri(1) * 2.0d0 - 1.0d0)
      end do
    end do
    strict_ok = lapack_strict_check_zgesvx(n, a_orig, lda)
    if (strict_ok) exit
  end do
  if (.not. strict_ok) then
    write (*, *) 'FAIL: strict check exhausted'
    stop 1
  end if

  do trans_idx = 1, 2
    trans = trans_values(trans_idx)
    write (*, *) 'Case: TRANS=', trans

    a = a_orig
    af = (0.0d0, 0.0d0)
    b = b_orig
    equed = 'N'
    call zgesvx(fact, trans, n, nrhs, a, lda, af, ldaf, ipiv, equed, r, c, b, ldb, x, ldx, rcond, ferr, berr, work, rwork,  &
        info)
    if (info /= 0) stop 0

    bdb = x_bar
    call zgesvx_b(trans, n, nrhs, af, adb, ldaf, ipiv, x, bdb, ldx, ldb, info)
    if (info /= 0) stop 0

    vjp_ad = 0.0d0
    do j = 1, n
      do i = 1, n
        vjp_ad = vjp_ad + dble(conjg(adb(i, j)) * a_dir(i, j))
      end do
    end do
    do j = 1, nrhs
      do i = 1, n
        vjp_ad = vjp_ad + dble(conjg(bdb(i, j)) * b_dir(i, j))
      end do
    end do

    a_plus = a_orig + h * a_dir
    b_plus = b_orig + h * b_dir
    af_w = (0.0d0, 0.0d0)
    equed = 'N'
    call zgesvx(fact, trans, n, nrhs, a_plus, lda, af_w, ldaf, ipiv, equed, r, c, b_plus, ldb, x_fd, ldx, rcond, ferr, berr,  &
        work, rwork, info_fd)
    if (info_fd /= 0) stop 0
    j_plus = 0.0d0
    do j = 1, nrhs
      do i = 1, n
        j_plus = j_plus + dble(conjg(x_fd(i, j)) * x_bar(i, j))
      end do
    end do

    a_minus = a_orig - h * a_dir
    b_minus = b_orig - h * b_dir
    af_w = (0.0d0, 0.0d0)
    equed = 'N'
    call zgesvx(fact, trans, n, nrhs, a_minus, lda, af_w, ldaf, ipiv, equed, r, c, b_minus, ldb, x_fd, ldx, rcond, ferr, berr,  &
        work, rwork, info_fd)
    if (info_fd /= 0) stop 0
    j_minus = 0.0d0
    do j = 1, nrhs
      do i = 1, n
        j_minus = j_minus + dble(conjg(x_fd(i, j)) * x_bar(i, j))
      end do
    end do

    vjp_fd = (j_plus - j_minus) / (2.0d0 * h)
    abs_err = abs(vjp_fd - vjp_ad)
    abs_ref = max(abs(vjp_ad), abs(vjp_fd), 1.0d-12)
    rel_err = abs_err / abs_ref
    bad = rel_err > 1.0d-3
    write (*, '(1x,a,es12.4)') 'Relative error (VJP vs FD): ', rel_err
    if (bad) stop 1
    write (*, '(1x,a)') 'PASS (this TRANS).'
  end do

  write (*, '(1x,a)') 'PASS.'
end program test_zgesvx_b
