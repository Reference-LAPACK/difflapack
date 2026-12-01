! Test CGTSV_D vs central FD (reference primal CGTSV).
program test_cgtsv_d
  use lapack_linear_test_helpers, only: lapack_strict_check_cgtsv
  implicit none

  integer, parameter :: n = 5, nrhs = 2, ldb = n
  integer, parameter :: nm1 = n - 1
  integer, parameter :: nm2 = max(1, n - 2)
  real, parameter :: h = 1.0e-4

  integer, parameter :: strict_mat_max_try = 128
  integer :: strict_try
  logical :: strict_ok

  integer :: info, info_fd, i, j
  integer :: ipiv(n), seed_array(33)
  real :: rr, ri

  complex :: dl(nm1), d(n), du(nm1), du2(nm2)
  complex :: dl_orig(nm1), d_orig(n), du_orig(nm1)
  complex :: dldl(nm1), dd(n), dudu(nm1)
  complex :: dldl_orig(nm1), dd_orig(n), dudu_orig(nm1)
  complex :: b(ldb, nrhs), bd(ldb, nrhs)
  complex :: b_orig(ldb, nrhs), bd_orig(ldb, nrhs)
  complex :: dl_plus(nm1), dl_minus(nm1), d_plus(n), d_minus(n)
  complex :: du_plus(nm1), du_minus(nm1)
  complex :: b_plus(ldb, nrhs), b_minus(ldb, nrhs)
  complex :: x_plus(ldb, nrhs), x_minus(ldb, nrhs)
  complex :: central_diff
  real :: max_err, rel_err

  external :: cgtsv, cgtsv_d

  strict_ok = .false.
  do strict_try = 1, strict_mat_max_try
    seed_array = 42 + strict_try - 1
    call random_seed(put=seed_array)

    do i = 1, n
      d_orig(i) = cmplx(3.0e0 * real(n), 0.0e0, 4)
    end do
    do i = 1, nm1
      call random_number(rr); call random_number(ri)
      dl_orig(i) = cmplx((rr * 2.0e0 - 1.0e0) * 0.25e0, (ri * 2.0e0 - 1.0e0) * 0.25e0, 4)
      call random_number(rr); call random_number(ri)
      du_orig(i) = cmplx((rr * 2.0e0 - 1.0e0) * 0.25e0, (ri * 2.0e0 - 1.0e0) * 0.25e0, 4)
      d_orig(i) = d_orig(i) + cmplx(abs(dl_orig(i)) + abs(du_orig(i)), 0.0e0, 4)
      d_orig(i + 1) = d_orig(i + 1) + cmplx(abs(dl_orig(i)) + abs(du_orig(i)), 0.0e0, 4)
    end do

    do j = 1, nrhs
      do i = 1, n
        call random_number(rr); call random_number(ri)
        b_orig(i, j) = cmplx(rr * 2.0e0 - 1.0e0, ri * 2.0e0 - 1.0e0, 4)
      end do
    end do

    do i = 1, nm1
      call random_number(rr); call random_number(ri)
      dldl_orig(i) = cmplx((rr * 2.0e0 - 1.0e0) * 0.08e0, (ri * 2.0e0 - 1.0e0) * 0.08e0, 4)
      call random_number(rr); call random_number(ri)
      dudu_orig(i) = cmplx((rr * 2.0e0 - 1.0e0) * 0.08e0, (ri * 2.0e0 - 1.0e0) * 0.08e0, 4)
    end do
    do i = 1, n
      call random_number(rr); call random_number(ri)
      dd_orig(i) = cmplx((rr * 2.0e0 - 1.0e0) * 0.08e0, (ri * 2.0e0 - 1.0e0) * 0.08e0, 4)
    end do
    do j = 1, nrhs
      do i = 1, n
        call random_number(rr); call random_number(ri)
        bd_orig(i, j) = cmplx(rr * 2.0e0 - 1.0e0, ri * 2.0e0 - 1.0e0, 4)
      end do
    end do

    strict_ok = lapack_strict_check_cgtsv(n, dl_orig, d_orig, du_orig)
    if (strict_ok) exit
  end do
  if (.not. strict_ok) stop 1

  dl = dl_orig
  d = d_orig
  du = du_orig
  b = b_orig
  dldl = dldl_orig
  dd = dd_orig
  dudu = dudu_orig
  bd = bd_orig
  call cgtsv_d(n, nrhs, dl, dldl, d, dd, du, dudu, du2, ipiv, b, bd, ldb, info)
  if (info /= 0) stop 1

  max_err = 0.0e0
  do j = 1, nrhs
    do i = 1, n
      dl_plus = dl_orig + h * dldl_orig
      d_plus = d_orig + h * dd_orig
      du_plus = du_orig + h * dudu_orig
      b_plus = b_orig + h * bd_orig
      call cgtsv(n, nrhs, dl_plus, d_plus, du_plus, b_plus, ldb, info_fd)
      if (info_fd /= 0) stop 0

      dl_minus = dl_orig - h * dldl_orig
      d_minus = d_orig - h * dd_orig
      du_minus = du_orig - h * dudu_orig
      b_minus = b_orig - h * bd_orig
      call cgtsv(n, nrhs, dl_minus, d_minus, du_minus, b_minus, ldb, info_fd)
      if (info_fd /= 0) stop 0

      x_plus = b_plus
      x_minus = b_minus
      central_diff = (x_plus(i, j) - x_minus(i, j)) / (2.0e0 * h)
      if (abs(bd(i, j)) > 1.0e-6) then
        rel_err = abs(central_diff - bd(i, j)) / abs(bd(i, j))
      else
        rel_err = abs(central_diff - bd(i, j))
      end if
      max_err = max(max_err, rel_err)
      if (rel_err > 2.0e-1) stop 1
    end do
  end do

  write (*, '(1x,a,es12.4)') 'Max rel err: ', max_err

end program test_cgtsv_d

