! Vector forward test for ZPTSV_DV vs central FD.
program test_zptsv_dv
  use lapack_linear_test_helpers, only: lapack_strict_check_zptsv
  implicit none

  integer, parameter :: n = 5, nrhs = 2, ldb = n, ndir = 2
  integer, parameter :: nm1 = n - 1
  double precision, parameter :: h = 1.0d-6

  integer, parameter :: strict_mat_max_try = 128
  integer :: strict_try
  logical :: strict_ok

  integer :: info, info_fd, i, j, idir
  integer :: seed_array(33)
  double precision :: rr, ri

  double precision :: d(n), dd(ndir, n), d_orig(n)
  double precision :: dd_orig(ndir, n), d_plus(n), d_minus(n)
  complex*16 :: e(nm1), b(ldb, nrhs), e_orig(nm1), b_orig(ldb, nrhs)
  complex*16 :: de(ndir, nm1), bd(ndir, ldb, nrhs)
  complex*16 :: de_orig(ndir, nm1), bd_orig(ndir, ldb, nrhs)
  complex*16 :: e_plus(nm1), e_minus(nm1), b_plus(ldb, nrhs), b_minus(ldb, nrhs)
  complex*16 :: central_diff
  double precision :: rel_err, max_err

  external :: zptsv, zptsv_dv

  strict_ok = .false.
  do strict_try = 1, strict_mat_max_try
    seed_array = 42 + strict_try - 1
    call random_seed(put=seed_array)

    do i = 1, n
      d_orig(i) = 2.0d0 * dble(n)
    end do
    do i = 1, nm1
      call random_number(rr); call random_number(ri)
      e_orig(i) = cmplx((rr * 2.0d0 - 1.0d0) * 0.2d0, (ri * 2.0d0 - 1.0d0) * 0.2d0, 8)
      d_orig(i) = d_orig(i) + abs(e_orig(i))
      d_orig(i + 1) = d_orig(i + 1) + abs(e_orig(i))
    end do

    do j = 1, nrhs
      do i = 1, n
        call random_number(rr); call random_number(ri)
        b_orig(i, j) = cmplx(rr * 2.0d0 - 1.0d0, ri * 2.0d0 - 1.0d0, 8)
      end do
    end do

    do idir = 1, ndir
      do i = 1, n
        call random_number(rr)
        dd_orig(idir, i) = (rr * 2.0d0 - 1.0d0) * 0.1d0
      end do
      do i = 1, nm1
        call random_number(rr); call random_number(ri)
        de_orig(idir, i) = cmplx((rr * 2.0d0 - 1.0d0) * 0.1d0, (ri * 2.0d0 - 1.0d0) * 0.1d0, 8)
      end do
      do j = 1, nrhs
        do i = 1, n
          call random_number(rr); call random_number(ri)
          bd_orig(idir, i, j) = cmplx(rr * 2.0d0 - 1.0d0, ri * 2.0d0 - 1.0d0, 8)
        end do
      end do
    end do

    strict_ok = lapack_strict_check_zptsv(n, d_orig, e_orig)
    if (strict_ok) exit
  end do
  if (.not. strict_ok) stop 1

  d = d_orig
  e = e_orig
  b = b_orig
  dd = dd_orig
  de = de_orig
  bd = bd_orig
  call zptsv_dv(n, nrhs, d, dd, e, de, b, bd, ldb, info, ndir)
  if (info /= 0) stop 1

  max_err = 0.0d0
  do idir = 1, ndir
    do j = 1, nrhs
      do i = 1, n
        d_plus = d_orig + h * dd_orig(idir, :)
        e_plus = e_orig + h * de_orig(idir, :)
        b_plus = b_orig + h * bd_orig(idir, :, :)
        call zptsv(n, nrhs, d_plus, e_plus, b_plus, ldb, info_fd)
        if (info_fd /= 0) stop 0

        d_minus = d_orig - h * dd_orig(idir, :)
        e_minus = e_orig - h * de_orig(idir, :)
        b_minus = b_orig - h * bd_orig(idir, :, :)
        call zptsv(n, nrhs, d_minus, e_minus, b_minus, ldb, info_fd)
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

end program test_zptsv_dv

