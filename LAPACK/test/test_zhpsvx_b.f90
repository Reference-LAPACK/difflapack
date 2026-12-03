! Reverse test for ZHPSVX_B.
program test_zhpsvx_b
  use lapack_linear_test_helpers, only: lapack_strict_check_zhpsvx
  implicit none

  integer, parameter :: n = 5, nrhs = 2, ldb = n, ldx = n
  integer, parameter :: npack = n * (n + 1) / 2
  double precision, parameter :: h = 1.0d-6
  double precision, parameter :: fail_tol = 3.0d-2
  character(len=1), parameter :: fact = 'N', uplo = 'L'

  integer, parameter :: strict_mat_max_try = 128
  integer :: strict_try, info, info_fd, i, j, kk
  integer :: ipiv(n), iseed(4)
  logical :: strict_ok
  double precision :: rr(1), ri(1), vjp_ad, vjp_fd, j_p, j_m, rel_err
  complex*16 :: ap(npack), afp(npack), b(ldb, nrhs), x(ldx, nrhs)
  complex*16 :: adb(npack), bdb(ldb, nrhs)
  complex*16 :: ap_orig(npack), b_orig(ldb, nrhs)
  complex*16 :: ap_dir(npack), b_dir(ldb, nrhs)
  complex*16 :: ap_p(npack), ap_m(npack), b_p(ldb, nrhs), b_m(ldb, nrhs)
  double precision :: rwork(3 * n), ferr(nrhs), berr(nrhs), rcond
  complex*16 :: work(3 * n)
  complex*16 :: afp_w(npack), x_fd(ldx, nrhs)
  complex*16 :: x_bar(ldb, nrhs)

  external :: zhpsvx, zhpsvx_b
  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
    end subroutine
  end interface

  strict_ok = .false.
  do strict_try = 1, strict_mat_max_try
    iseed = (/1383, MOD(2106+(42 + strict_try - 1)*7, 4096), MOD(2601+(42 + strict_try - 1)*13, 4096), 2*MOD(448+(42 + strict_try - 1)*19, 2048)+1/)
    kk = 0
    do j = 1, n
      do i = j, n
        kk = kk + 1
        if (i == j) then
          if (mod(j, 2) == 0) then
            ap_orig(kk) = cmplx(-2.5d0 * dble(n), 0.0d0, 8)
          else
            ap_orig(kk) = cmplx(2.5d0 * dble(n), 0.0d0, 8)
          end if
        else
          call dlarnv(1, iseed, 1, rr); call dlarnv(1, iseed, 1, ri)
          ap_orig(kk) = cmplx((rr(1) * 2.0d0 - 1.0d0) * 0.25d0, (ri(1) * 2.0d0 - 1.0d0) * 0.25d0, 8)
        end if
      end do
    end do
    kk = 0
    do j = 1, n
      do i = j, n
        kk = kk + 1
        call dlarnv(1, iseed, 1, rr); call dlarnv(1, iseed, 1, ri)
        if (i == j) then
          ap_dir(kk) = cmplx((rr(1) * 2.0d0 - 1.0d0) * 0.08d0, 0.0d0, 8)
        else
          ap_dir(kk) = cmplx((rr(1) * 2.0d0 - 1.0d0) * 0.08d0, (ri(1) * 2.0d0 - 1.0d0) * 0.08d0, 8)
        end if
      end do
    end do
    do j = 1, nrhs
      do i = 1, n
        call dlarnv(1, iseed, 1, rr); call dlarnv(1, iseed, 1, ri)
        b_orig(i, j) = cmplx(rr(1) * 2.0d0 - 1.0d0, ri(1) * 2.0d0 - 1.0d0, 8)
      end do
    end do
    do j = 1, nrhs
      do i = 1, n
        call dlarnv(1, iseed, 1, rr); call dlarnv(1, iseed, 1, ri)
        b_dir(i, j) = cmplx(rr(1) * 2.0d0 - 1.0d0, ri(1) * 2.0d0 - 1.0d0, 8)
      end do
    end do
    do j = 1, nrhs
      do i = 1, n
        call dlarnv(1, iseed, 1, rr); call dlarnv(1, iseed, 1, ri)
        x_bar(i, j) = cmplx(rr(1) * 2.0d0 - 1.0d0, ri(1) * 2.0d0 - 1.0d0, 8)
      end do
    end do
    strict_ok = lapack_strict_check_zhpsvx(uplo, n, ap_orig)
    if (strict_ok) exit
  end do
  if (.not. strict_ok) then
    write (*, *) 'FAIL: strict matrix check (ZHPSVX) exhausted tries'
    stop 1
  end if

  ap = ap_orig
  afp = (0.0d0, 0.0d0)
  b = b_orig
  call zhpsvx(fact, uplo, n, nrhs, ap, afp, ipiv, b, ldb, x, ldx, rcond, ferr, berr, work, rwork, info)
  if (info /= 0) stop 0

  bdb = x_bar
  call zhpsvx_b(uplo, n, nrhs, afp, adb, ipiv, x, bdb, ldx, ldb, info)
  if (info /= 0) stop 0

  vjp_ad = 0.0d0
  do kk = 1, npack
    vjp_ad = vjp_ad + dble(real(dconjg(adb(kk)) * ap_dir(kk)))
  end do
  do j = 1, nrhs
    do i = 1, n
      vjp_ad = vjp_ad + dble(real(dconjg(bdb(i, j)) * b_dir(i, j)))
    end do
  end do

  ap_p = ap_orig + h * ap_dir
  b_p = b_orig + h * b_dir
  afp_w = (0.0d0, 0.0d0)
  call zhpsvx(fact, uplo, n, nrhs, ap_p, afp_w, ipiv, b_p, ldb, x_fd, ldx, rcond, ferr, berr, work, rwork, info_fd)
  if (info_fd /= 0) stop 0
  j_p = 0.0d0
  do j = 1, nrhs
    do i = 1, n
      j_p = j_p + dble(real(dconjg(x_fd(i, j)) * x_bar(i, j)))
    end do
  end do
  ap_m = ap_orig - h * ap_dir
  b_m = b_orig - h * b_dir
  afp_w = (0.0d0, 0.0d0)
  call zhpsvx(fact, uplo, n, nrhs, ap_m, afp_w, ipiv, b_m, ldb, x_fd, ldx, rcond, ferr, berr, work, rwork, info_fd)
  if (info_fd /= 0) stop 0
  j_m = 0.0d0
  do j = 1, nrhs
    do i = 1, n
      j_m = j_m + dble(real(dconjg(x_fd(i, j)) * x_bar(i, j)))
    end do
  end do
  vjp_fd = (j_p - j_m) / (2.0d0 * h)
  rel_err = abs(vjp_fd - vjp_ad) / max(abs(vjp_ad), abs(vjp_fd), 1.0d-12)

  write (*, '(1x,a,es12.4)') 'Max rel err: ', rel_err

  if (rel_err > fail_tol) stop 1
end program test_zhpsvx_b
