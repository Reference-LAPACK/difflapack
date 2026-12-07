! Vector forward test for CGBSV_DV vs central FD.
program test_cgbsv_dv
  use lapack_linear_test_helpers, only: lapack_strict_check_cgbsv
  implicit none

  integer, parameter :: n = 8, kl = 2, ku = 1, nrhs = 2, ndir = 2
  integer, parameter :: ldab = 2 * kl + ku + 1
  integer, parameter :: ldb = n
  real, parameter :: h = 1.0e-3

  integer, parameter :: strict_mat_max_try = 128
  integer :: strict_try
  logical :: strict_ok

  integer :: info, info_fd, i, j, ir, idir, ilo, ihi, kd
  integer :: ipiv(n), iseed(4)
  real :: rr(1), ri(1)

  complex :: ab(ldab, n), b(ldb, nrhs)
  complex :: ab_orig(ldab, n), b_orig(ldb, nrhs)
  complex :: dab(ndir, ldab, n), dab_orig(ndir, ldab, n)
  complex :: bd(ndir, ldb, nrhs), bd_orig(ndir, ldb, nrhs)
  complex :: ab_plus(ldab, n), ab_minus(ldab, n)
  complex :: b_plus(ldb, nrhs), b_minus(ldb, nrhs)
  complex :: central_diff
  real :: rel_err, max_err

  external :: cgbsv, cgbsv_dv
  interface
    subroutine slarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      real, intent(out) :: x(*)
    end subroutine
  end interface

  strict_ok = .false.
  do strict_try = 1, strict_mat_max_try
    iseed = (/3819, MOD(459+(42 + strict_try - 1)*7, 4096), MOD(936+(42 + strict_try - 1)*13, 4096), 2*MOD(1771+(42 + strict_try - 1)*19, 2048)+1/)

    ab_orig = (0.0e0, 0.0e0)
    do j = 1, n
      ilo = max(1, j - ku)
      ihi = min(n, j + kl)
      do i = ilo, ihi
        if (i /= j) then
          call slarnv(1, iseed, 1, rr); call slarnv(1, iseed, 1, ri)
          kd = kl + ku + 1 + i - j
          ab_orig(kd, j) = cmplx((rr(1) * 2.0e0 - 1.0e0) * 0.15e0, (ri(1) * 2.0e0 - 1.0e0) * 0.15e0, 4)
        end if
      end do
      kd = kl + ku + 1
      ab_orig(kd, j) = ab_orig(kd, j) + cmplx(4.0e0 * real(n), 0.0e0, 4)
    end do

    dab_orig = (0.0e0, 0.0e0)
    do idir = 1, ndir
      do j = 1, n
        ilo = max(1, j - ku)
        ihi = min(n, j + kl)
        do i = ilo, ihi
          call slarnv(1, iseed, 1, rr); call slarnv(1, iseed, 1, ri)
          kd = kl + ku + 1 + i - j
          dab_orig(idir, kd, j) = cmplx((rr(1) * 2.0e0 - 1.0e0) * 0.05e0, (ri(1) * 2.0e0 - 1.0e0) * 0.05e0, 4)
        end do
      end do
      do ir = 1, nrhs
        do i = 1, n
          call slarnv(1, iseed, 1, rr); call slarnv(1, iseed, 1, ri)
          bd_orig(idir, i, ir) = cmplx(rr(1) * 2.0e0 - 1.0e0, ri(1) * 2.0e0 - 1.0e0, 4)
        end do
      end do
    end do

    do ir = 1, nrhs
      do i = 1, n
        call slarnv(1, iseed, 1, rr); call slarnv(1, iseed, 1, ri)
        b_orig(i, ir) = cmplx(rr(1) * 2.0e0 - 1.0e0, ri(1) * 2.0e0 - 1.0e0, 4)
      end do
    end do

    strict_ok = lapack_strict_check_cgbsv(n, kl, ku, ab_orig, ldab)
    if (strict_ok) exit
  end do
  if (.not. strict_ok) stop 1

  ab = ab_orig
  b = b_orig
  dab = dab_orig
  bd = bd_orig
  call cgbsv_dv(n, kl, ku, nrhs, ab, dab, ldab, ipiv, b, bd, ldb, info, ndir)
  if (info /= 0) stop 1

  max_err = 0.0e0
  do idir = 1, ndir
    do ir = 1, nrhs
      do i = 1, n
        ab_plus = ab_orig + h * dab_orig(idir, :, :)
        b_plus = b_orig + h * bd_orig(idir, :, :)
        call cgbsv(n, kl, ku, nrhs, ab_plus, ldab, ipiv, b_plus, ldb, info_fd)
        if (info_fd /= 0) stop 0

        ab_minus = ab_orig - h * dab_orig(idir, :, :)
        b_minus = b_orig - h * bd_orig(idir, :, :)
        call cgbsv(n, kl, ku, nrhs, ab_minus, ldab, ipiv, b_minus, ldb, info_fd)
        if (info_fd /= 0) stop 0

        central_diff = (b_plus(i, ir) - b_minus(i, ir)) / (2.0e0 * h)
        if (abs(bd(idir, i, ir)) > 1.0e-6) then
          rel_err = abs(central_diff - bd(idir, i, ir)) / abs(bd(idir, i, ir))
        else
          rel_err = abs(central_diff - bd(idir, i, ir))
        end if
        max_err = max(max_err, rel_err)
        if (rel_err > 2.0e-1) stop 1
      end do
    end do
  end do

  write (*, '(1x,a,es12.4)') 'Max rel err: ', max_err

end program test_cgbsv_dv

