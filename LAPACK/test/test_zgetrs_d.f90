! Test ZGETRS_D vs central FD (ZGETRF + ZGETRS; TRANS='N','T','C').
program test_zgetrs_d
  use lapack_linear_test_helpers, only: lapack_strict_check_zgesv
  implicit none

  integer, parameter :: n = 5, nrhs = 2, lda = n, ldb = n
  double precision, parameter :: h = 1.0d-6

  integer, parameter :: strict_mat_max_try = 128
  integer :: strict_try
  logical :: strict_ok

  integer :: info, info_fd, i, j, itrans
  character(len=1) :: trans
  integer :: ipiv(n), iseed(4)
  double precision :: rr(1), ri(1)
  complex*16 :: a(lda, n), b(ldb, nrhs), ad(lda, n), bd(ldb, nrhs)
  complex*16 :: a_orig(lda, n), b_orig(ldb, nrhs)
  complex*16 :: ad_orig(lda, n), bd_orig(ldb, nrhs)
  complex*16 :: a_plus(lda, n), a_minus(lda, n)
  complex*16 :: b_plus(ldb, nrhs), b_minus(ldb, nrhs)
  complex*16 :: x_plus(ldb, nrhs), x_minus(ldb, nrhs)
  complex*16 :: central_diff
  double precision :: max_err, rel_err

  external :: zgetrf, zgetrs, zgetrs_d
  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
    end subroutine
  end interface

  strict_ok = .false.
  do strict_try = 1, strict_mat_max_try
    iseed = (/1116, MOD(2490+(42 + strict_try - 1)*7, 4096), MOD(1011+(42 + strict_try - 1)*13, 4096), 2*MOD(1474+(42 + strict_try - 1)*19, 2048)+1/)
    do j = 1, n
      do i = 1, n
        call dlarnv(1, iseed, 1, rr); call dlarnv(1, iseed, 1, ri)
        a_orig(i, j) = cmplx((rr(1) * 2.0e0 - 1.0e0) * 0.3e0, (ri(1) * 2.0e0 - 1.0e0) * 0.3e0, 8)
      end do
      a_orig(j, j) = a_orig(j, j) + cmplx(dble(n), 0.0d0, 8)
    end do
    do j = 1, nrhs
      do i = 1, n
        call dlarnv(1, iseed, 1, rr); call dlarnv(1, iseed, 1, ri)
        b_orig(i, j) = cmplx(rr(1) * 2.0e0 - 1.0e0, ri(1) * 2.0e0 - 1.0e0, 8)
      end do
    end do
    do j = 1, n
      do i = 1, n
        call dlarnv(1, iseed, 1, rr); call dlarnv(1, iseed, 1, ri)
        ad_orig(i, j) = cmplx(rr(1) * 2.0e0 - 1.0e0, ri(1) * 2.0e0 - 1.0e0, 8)
      end do
    end do
    do j = 1, nrhs
      do i = 1, n
        call dlarnv(1, iseed, 1, rr); call dlarnv(1, iseed, 1, ri)
        bd_orig(i, j) = cmplx(rr(1) * 2.0e0 - 1.0e0, ri(1) * 2.0e0 - 1.0e0, 8)
      end do
    end do
    strict_ok = lapack_strict_check_zgesv(n, a_orig, lda)
    if (strict_ok) exit
  end do
  if (.not. strict_ok) stop 1

  a = a_orig
  call zgetrf(n, n, a, lda, ipiv, info)
  if (info /= 0) stop 1

  max_err = 0.0d0
  do itrans = 1, 3
    if (itrans == 1) then
      trans = 'N'
    else if (itrans == 2) then
      trans = 'T'
    else
      trans = 'C'
    end if
    b = b_orig
    call zgetrs(trans, n, nrhs, a, lda, ipiv, b, ldb, info)
    if (info /= 0) stop 1
    ad = ad_orig
    bd = bd_orig
    call zgetrs_d(trans, n, nrhs, a, ad, lda, ipiv, b, bd, ldb, info)
    if (info /= 0) stop 1
    do j = 1, nrhs
      do i = 1, n
        a_plus = a_orig + h * ad_orig
        b_plus = b_orig + h * bd_orig
        call zgetrf(n, n, a_plus, lda, ipiv, info_fd)
        if (info_fd /= 0) stop 0
        call zgetrs(trans, n, nrhs, a_plus, lda, ipiv, b_plus, ldb, info_fd)
        if (info_fd /= 0) stop 0
        a_minus = a_orig - h * ad_orig
        b_minus = b_orig - h * bd_orig
        call zgetrf(n, n, a_minus, lda, ipiv, info_fd)
        if (info_fd /= 0) stop 0
        call zgetrs(trans, n, nrhs, a_minus, lda, ipiv, b_minus, ldb, info_fd)
        if (info_fd /= 0) stop 0
        x_plus = b_plus
        x_minus = b_minus
        central_diff = (x_plus(i, j) - x_minus(i, j)) / (2.0d0 * h)
        if (abs(bd(i, j)) > 1.0d-6) then
          rel_err = abs(central_diff - bd(i, j)) / abs(bd(i, j))
        else
          rel_err = abs(central_diff - bd(i, j))
        end if
        max_err = max(max_err, rel_err)
        if (rel_err > 2.0d-1) stop 1
      end do
    end do
  end do

  write (*, '(1x,a,es12.4)') 'Max rel err: ', max_err

end program test_zgetrs_d
