! ZPOTRS_D vs FD (ZPOTRF + ZPOTRS; FD via ZPOSV on perturbed A,B).
program test_zpotrs_d
  use lapack_linear_test_helpers, only: lapack_strict_check_zposv
  implicit none
  integer, parameter :: n = 5, nrhs = 2, lda = n, ldb = n
  double precision, parameter :: h = 1.0d-6
  character(len=1), parameter :: uplo = 'L'
  integer, parameter :: strict_mat_max_try = 128
  integer :: strict_try, info, info_fd, i, j
  logical :: strict_ok
  integer :: iseed(4)
  double precision :: rr(1), ri(1), max_err, rel_err
  complex*16 :: a(lda, n), b(ldb, nrhs), ad(lda, n), bd(ldb, nrhs)
  complex*16 :: a_orig(lda, n), b_orig(ldb, nrhs), ad_orig(lda, n), bd_orig(ldb, nrhs)
  complex*16 :: a_plus(lda, n), a_minus(lda, n), b_plus(ldb, nrhs), b_minus(ldb, nrhs)
  complex*16 :: x_plus(ldb, nrhs), x_minus(ldb, nrhs), central_diff
  external :: zpotrf, zpotrs, zpotrs_d, zposv
  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
    end subroutine
  end interface

  strict_ok = .false.
  do strict_try = 1, strict_mat_max_try
    iseed = (/3576, MOD(3538+(42 + strict_try - 1)*7, 4096), MOD(1577+(42 + strict_try - 1)*13, 4096), 2*MOD(1103+(42 + strict_try - 1)*19, 2048)+1/)
    do j = 1, n
      do i = j, n
        if (i == j) then
          call dlarnv(1, iseed, 1, rr)
          a_orig(i, j) = cmplx(dble(n) + rr(1), 0.0d0, 8)
        else
          call dlarnv(1, iseed, 1, rr); call dlarnv(1, iseed, 1, ri)
          a_orig(i, j) = cmplx((rr(1) * 2.0e0 - 1.0e0) * 0.3e0, (ri(1) * 2.0e0 - 1.0e0) * 0.3e0, 8)
        end if
      end do
    end do
    do j = 1, n
      do i = 1, j - 1
        a_orig(i, j) = conjg(a_orig(j, i))
      end do
    end do
    do j = 1, nrhs
      do i = 1, n
        call dlarnv(1, iseed, 1, rr); call dlarnv(1, iseed, 1, ri)
        b_orig(i, j) = cmplx(rr(1) * 2.0e0 - 1.0e0, ri(1) * 2.0e0 - 1.0e0, 8)
      end do
    end do
    do j = 1, n
      do i = j, n
        if (i == j) then
          call dlarnv(1, iseed, 1, rr)
          ad_orig(i, j) = cmplx((rr(1) * 2.0e0 - 1.0e0) * 0.1e0, 0.0d0, 8)
        else
          call dlarnv(1, iseed, 1, rr); call dlarnv(1, iseed, 1, ri)
          ad_orig(i, j) = cmplx((rr(1) * 2.0e0 - 1.0e0) * 0.1e0, (ri(1) * 2.0e0 - 1.0e0) * 0.1e0, 8)
        end if
      end do
    end do
    do j = 1, n
      do i = 1, j - 1
        ad_orig(i, j) = conjg(ad_orig(j, i))
      end do
    end do
    do j = 1, nrhs
      do i = 1, n
        call dlarnv(1, iseed, 1, rr); call dlarnv(1, iseed, 1, ri)
        bd_orig(i, j) = cmplx(rr(1) * 2.0e0 - 1.0e0, ri(1) * 2.0e0 - 1.0e0, 8)
      end do
    end do
    strict_ok = lapack_strict_check_zposv(n, a_orig, lda)
    if (strict_ok) exit
  end do
  if (.not. strict_ok) stop 1

  a = a_orig
  call zpotrf(uplo, n, a, lda, info)
  if (info /= 0) stop 1
  b = b_orig
  call zpotrs(uplo, n, nrhs, a, lda, b, ldb, info)
  if (info /= 0) stop 1
  ad = ad_orig
  bd = bd_orig
  call zpotrs_d(uplo, n, nrhs, a, ad, lda, b, bd, ldb, info)
  if (info /= 0) stop 1

  max_err = 0.0d0
  do j = 1, nrhs
    do i = 1, n
      a_plus = a_orig + h * ad_orig
      b_plus = b_orig + h * bd_orig
      call zposv(uplo, n, nrhs, a_plus, lda, b_plus, ldb, info_fd)
      if (info_fd /= 0) stop 0
      a_minus = a_orig - h * ad_orig
      b_minus = b_orig - h * bd_orig
      call zposv(uplo, n, nrhs, a_minus, lda, b_minus, ldb, info_fd)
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

  write (*, '(1x,a,es12.4)') 'Max rel err: ', max_err

end program test_zpotrs_d
