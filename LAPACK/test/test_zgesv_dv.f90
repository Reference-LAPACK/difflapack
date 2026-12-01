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
  integer :: ipiv(n), seed_array(33)
  double precision :: rr, ri

  complex*16 :: a(lda, n), b(ldb, nrhs)
  complex*16 :: a_orig(lda, n), b_orig(ldb, nrhs)
  complex*16 :: ad(ndir, lda, n), bd(ndir, ldb, nrhs)
  complex*16 :: ad_orig(ndir, lda, n), bd_orig(ndir, ldb, nrhs)
  complex*16 :: a_plus(lda, n), a_minus(lda, n)
  complex*16 :: b_plus(ldb, nrhs), b_minus(ldb, nrhs)
  complex*16 :: central_diff
  double precision :: rel_err, max_err

  external :: zgesv, zgesv_dv

  strict_ok = .false.
  do strict_try = 1, strict_mat_max_try
    seed_array = 42 + strict_try - 1
    call random_seed(put=seed_array)

    do j = 1, n
      do i = 1, n
        call random_number(rr)
        call random_number(ri)
        a_orig(i, j) = cmplx((rr * 2.0d0 - 1.0d0) * 0.3d0, (ri * 2.0d0 - 1.0d0) * 0.3d0, 8)
      end do
      a_orig(j, j) = a_orig(j, j) + cmplx(dble(n), 0.0d0, 8)
    end do

    do j = 1, nrhs
      do i = 1, n
        call random_number(rr)
        call random_number(ri)
        b_orig(i, j) = cmplx(rr * 2.0d0 - 1.0d0, ri * 2.0d0 - 1.0d0, 8)
      end do
    end do

    do idir = 1, ndir
      do j = 1, n
        do i = 1, n
          call random_number(rr)
          call random_number(ri)
          ad_orig(idir, i, j) = cmplx(rr * 2.0d0 - 1.0d0, ri * 2.0d0 - 1.0d0, 8)
        end do
      end do
      do j = 1, nrhs
        do i = 1, n
          call random_number(rr)
          call random_number(ri)
          bd_orig(idir, i, j) = cmplx(rr * 2.0d0 - 1.0d0, ri * 2.0d0 - 1.0d0, 8)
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

