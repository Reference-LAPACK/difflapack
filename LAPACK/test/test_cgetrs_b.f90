! Scalar reverse: CGETRS_B vs FD, Re sum conjg(X)*Xbar (TRANS N, C, and T).
program test_cgetrs_b
  use lapack_linear_test_helpers, only: lapack_strict_check_cgesv
  implicit none
  external :: cgetrf, cgetrs, cgetrs_b
  interface
    subroutine slarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      real, intent(out) :: x(*)
    end subroutine
  end interface
  integer, parameter :: n = 5, nrhs = 2, lda = n, ldb = n
  real, parameter :: h = 1.0e-4
  integer, parameter :: strict_mat_max_try = 128
  integer :: strict_try, info, info_fd, i, j, itrans
  character(len=1) :: trans
  logical :: strict_ok
  integer :: ipiv(n), ipiv_fd(n), iseed(4)
  real :: rr(1), ri(1)
  complex :: a(lda, n), b(ldb, nrhs)
  complex :: a_orig(lda, n), b_orig(ldb, nrhs), adb(lda, n), bdb(ldb, nrhs)
  complex :: x_bar(ldb, nrhs), a_dir(lda, n), b_dir(ldb, nrhs)
  complex :: a_plus(lda, n), a_minus(lda, n), b_plus(ldb, nrhs), b_minus(ldb, nrhs)
  real :: vjp_ad, vjp_fd, j_plus, j_minus, abs_error, abs_reference, relative_error
  logical :: bad

  strict_ok = .false.
  do strict_try = 1, strict_mat_max_try
    iseed = (/1396, MOD(1015+(42 + strict_try - 1)*7, 4096), MOD(841+(42 + strict_try - 1)*13, 4096), 2*MOD(1727+(42 + strict_try - 1)*19, 2048)+1/)
    do j = 1, n
      do i = 1, n
        call slarnv(1, iseed, 1, rr); call slarnv(1, iseed, 1, ri)
        a_orig(i, j) = cmplx((rr(1) * 2.0e0 - 1.0e0) * 0.3e0, (ri(1) * 2.0e0 - 1.0e0) * 0.3e0, 4)
      end do
      a_orig(j, j) = a_orig(j, j) + cmplx(real(n), 0.0e0, 4)
    end do
    do j = 1, nrhs
      do i = 1, n
        call slarnv(1, iseed, 1, rr); call slarnv(1, iseed, 1, ri)
        b_orig(i, j) = cmplx(rr(1) * 2.0e0 - 1.0e0, ri(1) * 2.0e0 - 1.0e0, 4)
        call slarnv(1, iseed, 1, rr); call slarnv(1, iseed, 1, ri)
        b_dir(i, j) = cmplx(rr(1) * 2.0e0 - 1.0e0, ri(1) * 2.0e0 - 1.0e0, 4)
        call slarnv(1, iseed, 1, rr); call slarnv(1, iseed, 1, ri)
        x_bar(i, j) = cmplx(rr(1) * 2.0e0 - 1.0e0, ri(1) * 2.0e0 - 1.0e0, 4)
      end do
    end do
    do j = 1, n
      do i = 1, n
        call slarnv(1, iseed, 1, rr); call slarnv(1, iseed, 1, ri)
        a_dir(i, j) = cmplx(rr(1) * 2.0e0 - 1.0e0, ri(1) * 2.0e0 - 1.0e0, 4)
      end do
    end do
    strict_ok = lapack_strict_check_cgesv(n, a_orig, lda)
    if (strict_ok) exit
  end do
  if (.not. strict_ok) stop 1

  a = a_orig
  call cgetrf(n, n, a, lda, ipiv, info)
  if (info /= 0) stop 0

  do itrans = 1, 3
    if (itrans == 1) then
      trans = 'N'
    else if (itrans == 2) then
      trans = 'C'
    else
      trans = 'T'
    end if
    b = b_orig
    call cgetrs(trans, n, nrhs, a, lda, ipiv, b, ldb, info)
    if (info /= 0) stop 0
    bdb = x_bar
    call cgetrs_b(trans, n, nrhs, a, adb, lda, ipiv, b, bdb, ldb, info)
    if (info /= 0) stop 0
    vjp_ad = 0.0e0
    do j = 1, n
      do i = 1, n
        vjp_ad = vjp_ad + real(real(conjg(adb(i, j)) * a_dir(i, j)))
      end do
    end do
    do j = 1, nrhs
      do i = 1, n
        vjp_ad = vjp_ad + real(real(conjg(bdb(i, j)) * b_dir(i, j)))
      end do
    end do
    a_plus = a_orig + h * a_dir
    b_plus = b_orig + h * b_dir
    call cgetrf(n, n, a_plus, lda, ipiv_fd, info_fd)
    if (info_fd /= 0) stop 0
    call cgetrs(trans, n, nrhs, a_plus, lda, ipiv_fd, b_plus, ldb, info_fd)
    if (info_fd /= 0) stop 0
    j_plus = 0.0e0
    do j = 1, nrhs
      do i = 1, n
        j_plus = j_plus + real(real(conjg(b_plus(i, j)) * x_bar(i, j)))
      end do
    end do
    a_minus = a_orig - h * a_dir
    b_minus = b_orig - h * b_dir
    call cgetrf(n, n, a_minus, lda, ipiv_fd, info_fd)
    if (info_fd /= 0) stop 0
    call cgetrs(trans, n, nrhs, a_minus, lda, ipiv_fd, b_minus, ldb, info_fd)
    if (info_fd /= 0) stop 0
    j_minus = 0.0e0
    do j = 1, nrhs
      do i = 1, n
        j_minus = j_minus + real(real(conjg(b_minus(i, j)) * x_bar(i, j)))
      end do
    end do
    vjp_fd = (j_plus - j_minus) / (2.0e0 * h)
    abs_error = abs(vjp_fd - vjp_ad)
    abs_reference = max(abs(vjp_ad), abs(vjp_fd), 1.0e-12)
    relative_error = abs_error / abs_reference
    bad = relative_error > 2.0e-1
    if (bad) stop 1
  end do

  write (*, '(1x,a,es12.4)') 'Max rel err (VJP vs FD): ', relative_error

end program test_cgetrs_b
