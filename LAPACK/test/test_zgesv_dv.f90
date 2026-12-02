! Vector forward test for ZGESV_DV vs central FD.
program test_zgesv_dv
  use lapack_linear_test_helpers, only: lapack_strict_check_zgesv
  implicit none

  integer, parameter :: n = 5, nrhs = 2, lda = n, ldb = n, ndir = 2
  double precision, parameter :: h = 1.0d-6

  integer, parameter :: strict_mat_max_try = 128
  integer :: strict_try
  logical :: strict_ok

  integer :: info, info_fd, i, j, idir
  integer :: ipiv(n), iseed(4)
  double precision :: rr(1), ri(1)

  complex*16 :: a(lda, n), b(ldb, nrhs)
  complex*16 :: a_orig(lda, n), b_orig(ldb, nrhs)
  complex*16 :: ad(ndir, lda, n), bd(ndir, ldb, nrhs)
  complex*16 :: ad_orig(ndir, lda, n), bd_orig(ndir, ldb, nrhs)
  complex*16 :: a_plus(lda, n), a_minus(lda, n)
  complex*16 :: b_plus(ldb, nrhs), b_minus(ldb, nrhs)
  complex*16 :: central_diff
  double precision :: rel_err, max_err

  external :: zgesv, zgesv_dv
  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
    end subroutine
  end interface

  strict_ok = .false.
  do strict_try = 1, strict_mat_max_try
    iseed = (/530, MOD(3109+(42 + strict_try - 1)*7, 4096), MOD(475+(42 + strict_try - 1)*13, 4096), 2*MOD(908+(42 + strict_try - 1)*19, 2048)+1/)

    do j = 1, n
      do i = 1, n
        call dlarnv(1, iseed, 1, rr)
        call dlarnv(1, iseed, 1, ri)
        a_orig(i, j) = cmplx((rr(1) * 2.0d0 - 1.0d0) * 0.3d0, (ri(1) * 2.0d0 - 1.0d0) * 0.3d0, 8)
      end do
      a_orig(j, j) = a_orig(j, j) + cmplx(dble(n), 0.0d0, 8)
    end do

    do j = 1, nrhs
      do i = 1, n
        call dlarnv(1, iseed, 1, rr)
        call dlarnv(1, iseed, 1, ri)
        b_orig(i, j) = cmplx(rr(1) * 2.0d0 - 1.0d0, ri(1) * 2.0d0 - 1.0d0, 8)
      end do
    end do

    do idir = 1, ndir
      do j = 1, n
        do i = 1, n
          call dlarnv(1, iseed, 1, rr)
          call dlarnv(1, iseed, 1, ri)
          ad_orig(idir, i, j) = cmplx(rr(1) * 2.0d0 - 1.0d0, ri(1) * 2.0d0 - 1.0d0, 8)
        end do
      end do
      do j = 1, nrhs
        do i = 1, n
          call dlarnv(1, iseed, 1, rr)
          call dlarnv(1, iseed, 1, ri)
          bd_orig(idir, i, j) = cmplx(rr(1) * 2.0d0 - 1.0d0, ri(1) * 2.0d0 - 1.0d0, 8)
        end do
      end do
    end do

    strict_ok = lapack_strict_check_zgesv(n, a_orig, lda)
    if (strict_ok) exit
  end do
  if (.not. strict_ok) stop 1

  a = a_orig
  b = b_orig
  ad = ad_orig
  bd = bd_orig
  call zgesv_dv(n, nrhs, a, ad, lda, ipiv, b, bd, ldb, info, ndir)
  if (info /= 0) stop 1

  max_err = 0.0d0
  do idir = 1, ndir
    do j = 1, nrhs
      do i = 1, n
        a_plus = a_orig + h * ad_orig(idir, :, :)
        b_plus = b_orig + h * bd_orig(idir, :, :)
        call zgesv(n, nrhs, a_plus, lda, ipiv, b_plus, ldb, info_fd)
        if (info_fd /= 0) stop 0

        a_minus = a_orig - h * ad_orig(idir, :, :)
        b_minus = b_orig - h * bd_orig(idir, :, :)
        call zgesv(n, nrhs, a_minus, lda, ipiv, b_minus, ldb, info_fd)
        if (info_fd /= 0) stop 0

        central_diff = (b_plus(i, j) - b_minus(i, j)) / (2.0d0 * h)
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

end program test_zgesv_dv

