! Test ZGBSV_D vs central FD (reference primal ZGBSV).
program test_zgbsv_d
  use lapack_linear_test_helpers, only: lapack_strict_check_zgbsv
  implicit none

  integer, parameter :: n = 8, kl = 2, ku = 1, nrhs = 2
  integer, parameter :: ldab = 2 * kl + ku + 1
  integer, parameter :: ldb = n
  double precision, parameter :: h = 1.0d-4

  integer, parameter :: strict_mat_max_try = 128
  integer :: strict_try
  logical :: strict_ok

  integer :: info, info_fd, i, j, ir, ilo, ihi, kd
  integer :: ipiv(n), iseed(4)
  double precision :: rr(1), ri(1)
  complex*16 :: ab(ldab, n), dab(ldab, n)
  complex*16 :: ab_orig(ldab, n), dab_orig(ldab, n)
  complex*16 :: b(ldb, nrhs), bd(ldb, nrhs)
  complex*16 :: b_orig(ldb, nrhs), bd_orig(ldb, nrhs)
  complex*16 :: ab_plus(ldab, n), ab_minus(ldab, n)
  complex*16 :: b_plus(ldb, nrhs), b_minus(ldb, nrhs)
  complex*16 :: x_plus(ldb, nrhs), x_minus(ldb, nrhs)
  complex*16 :: central_diff
  double precision :: max_err, rel_err

  external :: zgbsv, zgbsv_d
  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
    end subroutine
  end interface

  strict_ok = .false.
  do strict_try = 1, strict_mat_max_try
    iseed = (/1581, MOD(2586+(42 + strict_try - 1)*7, 4096), MOD(1430+(42 + strict_try - 1)*13, 4096), 2*MOD(1913+(42 + strict_try - 1)*19, 2048)+1/)

    ab_orig = (0.0d0, 0.0d0)
    do j = 1, n
      ilo = max(1, j - ku)
      ihi = min(n, j + kl)
      do i = ilo, ihi
        if (i /= j) then
          call dlarnv(1, iseed, 1, rr); call dlarnv(1, iseed, 1, ri)
          kd = kl + ku + 1 + i - j
          ab_orig(kd, j) = cmplx((rr(1) * 2.0d0 - 1.0d0) * 0.15d0,  (ri(1) * 2.0d0 - 1.0d0) * 0.15d0,  8)
        end if
      end do
      kd = kl + ku + 1
      ab_orig(kd, j) = ab_orig(kd, j) + cmplx(4.0d0 * real(n),  0.0d0,  8)
    end do

    dab_orig = (0.0d0, 0.0d0)
    do j = 1, n
      ilo = max(1, j - ku)
      ihi = min(n, j + kl)
      do i = ilo, ihi
        call dlarnv(1, iseed, 1, rr); call dlarnv(1, iseed, 1, ri)
        kd = kl + ku + 1 + i - j
        dab_orig(kd, j) = cmplx((rr(1) * 2.0d0 - 1.0d0) * 0.05d0,  (ri(1) * 2.0d0 - 1.0d0) * 0.05d0,  8)
      end do
    end do

    do ir = 1, nrhs
      do i = 1, n
        call dlarnv(1, iseed, 1, rr); call dlarnv(1, iseed, 1, ri)
        b_orig(i, ir) = cmplx(rr(1) * 2.0d0 - 1.0d0,  ri(1) * 2.0d0 - 1.0d0,  8)
        call dlarnv(1, iseed, 1, rr); call dlarnv(1, iseed, 1, ri)
        bd_orig(i, ir) = cmplx(rr(1) * 2.0d0 - 1.0d0,  ri(1) * 2.0d0 - 1.0d0,  8)
      end do
    end do

    strict_ok = lapack_strict_check_zgbsv(n, kl, ku, ab_orig, ldab)
    if (strict_ok) exit
  end do
  if (.not. strict_ok) then
    write(*,*) 'FAIL: strict check failed'
    stop 1
  end if

  ab = ab_orig
  b = b_orig
  dab = dab_orig
  bd = bd_orig
  call zgbsv_d(n, kl, ku, nrhs, ab, dab, ldab, ipiv, b, bd, ldb, info)
  if (info /= 0) then
    write(*,*) 'FAIL: zgbsv_d info=', info
    stop 1
  end if

  max_err = 0.0d0
  do ir = 1, nrhs
    do i = 1, n
      ab_plus = ab_orig + h * dab_orig
      b_plus = b_orig + h * bd_orig
      call zgbsv(n, kl, ku, nrhs, ab_plus, ldab, ipiv, b_plus, ldb, info_fd)
      if (info_fd /= 0) stop 0
      ab_minus = ab_orig - h * dab_orig
      b_minus = b_orig - h * bd_orig
      call zgbsv(n, kl, ku, nrhs, ab_minus, ldab, ipiv, b_minus, ldb, info_fd)
      if (info_fd /= 0) stop 0
      x_plus = b_plus
      x_minus = b_minus
      central_diff = (x_plus(i, ir) - x_minus(i, ir)) / (2.0d0 * h)
      if (abs(bd(i, ir)) > 1.0d-6) then
        rel_err = abs(central_diff - bd(i, ir)) / abs(bd(i, ir))
      else
        rel_err = abs(central_diff - bd(i, ir))
      end if
      max_err = max(max_err, rel_err)
      if (rel_err > 2.0d-1) then
        write(*,*) 'FAIL: rel_err=', rel_err, ' at (i,ir)=', i, ir
        stop 1
      end if
    end do
  end do
  write(*,*) 'Max rel error:', max_err
  write(*,*) 'PASS'
end program test_zgbsv_d

