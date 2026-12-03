! Vector forward test for CGBSVX_DV (CGBSVX AB storage); TRANS='N' and 'C'.
program test_cgbsvx_dv
  use lapack_linear_test_helpers, only: lapack_strict_check_cgbsv
  implicit none

  integer, parameter :: n = 8, kl = 2, ku = 1, nrhs = 2, ndir = 2
  integer, parameter :: ldab = kl + ku + 1, ldafb = 2 * kl + ku + 1, ldx = n, ldb = n, ldab_trf = ldafb
  real, parameter :: h = 1.0e-4
  character(len=1), parameter :: fact = 'N'
  character(len=1) :: trans
  character(len=1) :: trans_values(2)
  integer :: trans_idx

  integer, parameter :: strict_mat_max_try = 128
  integer :: strict_try, info, info_fd, i, j, ir, ilo, ihi, kd, kdt, idir
  integer :: ipiv(n), iseed(4)
  real :: rwork(n)
  logical :: strict_ok
  real :: rr(1), ri(1)
  complex :: ab(ldab, n), afb(ldafb, n), b(ldb, nrhs), x(ldx, nrhs)
  complex :: dab(ndir, ldab, n), bd(ndir, ldb, nrhs)
  complex :: ab_orig(ldab, n), dab_orig(ndir, ldab, n), b_orig(ldb, nrhs), bd_orig(ndir, ldb, nrhs)
  complex :: ab_trf(ldab_trf, n), work(2 * n)
  real :: r(n), c(n), ferr(nrhs), berr(nrhs), rcond
  character(len=1) :: equed
  complex :: ab_plus(ldab, n), ab_minus(ldab, n), b_plus(ldb, nrhs), b_minus(ldb, nrhs)
  complex :: af_w(ldafb, n), x_plus(ldx, nrhs), x_minus(ldx, nrhs), central_diff
  real :: rel_err, max_err

  external :: cgbsvx, cgbsvx_dv
  interface
    subroutine slarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      real, intent(out) :: x(*)
    end subroutine
  end interface

  write (*, '(1x,a)') 'Testing CGBSVX_DV'
  strict_ok = .false.
  do strict_try = 1, strict_mat_max_try
    iseed = (/576, MOD(1329+(42 + strict_try - 1)*7, 4096), MOD(2366+(42 + strict_try - 1)*13, 4096), 2*MOD(1994+(42 + strict_try - 1)*19, 2048)+1/)
    ab_orig = (0.0e0, 0.0e0)
    do j = 1, n
      ilo = max(1, j - ku)
      ihi = min(n, j + kl)
      do i = ilo, ihi
        if (i /= j) then
          call slarnv(1, iseed, 1, rr)
          call slarnv(1, iseed, 1, ri)
          kd = ku + 1 + i - j
          ab_orig(kd, j) = cmplx((rr(1) * 2.0e0 - 1.0e0) * 0.15e0, (ri(1) * 2.0e0 - 1.0e0) * 0.15e0, 4)
        end if
      end do
      kd = ku + 1
      ab_orig(kd, j) = ab_orig(kd, j) + cmplx(4.0e0 * real(n), 0.0e0, 4)
    end do
    do idir = 1, ndir
      do j = 1, n
        ilo = max(1, j - ku)
        ihi = min(n, j + kl)
        do i = ilo, ihi
          call slarnv(1, iseed, 1, rr)
          call slarnv(1, iseed, 1, ri)
          kd = ku + 1 + i - j
          dab_orig(idir, kd, j) = cmplx((rr(1) * 2.0e0 - 1.0e0) * 0.05e0, (ri(1) * 2.0e0 - 1.0e0) * 0.05e0, 4)
        end do
      end do
    end do
    do ir = 1, nrhs
      do i = 1, n
        call slarnv(1, iseed, 1, rr)
        call slarnv(1, iseed, 1, ri)
        b_orig(i, ir) = cmplx(rr(1) * 2.0e0 - 1.0e0, ri(1) * 2.0e0 - 1.0e0, 4)
      end do
    end do
    do idir = 1, ndir
      do ir = 1, nrhs
        do i = 1, n
          call slarnv(1, iseed, 1, rr)
          call slarnv(1, iseed, 1, ri)
          bd_orig(idir, i, ir) = cmplx(rr(1) * 2.0e0 - 1.0e0, ri(1) * 2.0e0 - 1.0e0, 4)
        end do
      end do
    end do
    ab_trf = (0.0e0, 0.0e0)
    do j = 1, n
      ilo = max(1, j - ku)
      ihi = min(n, j + kl)
      do i = ilo, ihi
        kd = ku + 1 + i - j
        kdt = kl + ku + 1 + i - j
        ab_trf(kdt, j) = ab_orig(kd, j)
      end do
    end do
    strict_ok = lapack_strict_check_cgbsv(n, kl, ku, ab_trf, ldab_trf)
    if (strict_ok) exit
  end do
  if (.not. strict_ok) stop 1

  trans_values(1) = 'N'
  trans_values(2) = 'C'
  do trans_idx = 1, 2
    trans = trans_values(trans_idx)
    write (*, *) 'Case: TRANS=', trans

  ab = ab_orig
  afb = (0.0e0, 0.0e0)
  b = b_orig
  dab = dab_orig
  bd = bd_orig
  equed = 'N'
  call cgbsvx_dv(fact, trans, n, kl, ku, nrhs, ab, ldab, afb, ldafb, dab, ipiv, equed, r, c, b, ldb, x, ldx, rcond, ferr,  &
        berr, work, rwork, bd, ndir, info)
  if (info /= 0) stop 1

  max_err = 0.0e0
  do idir = 1, ndir
    do ir = 1, nrhs
      do i = 1, n
        ab_plus = ab_orig + h * dab_orig(idir, :, :)
        b_plus = b_orig + h * bd_orig(idir, :, :)
        af_w = (0.0e0, 0.0e0)
        equed = 'N'
        call cgbsvx(fact, trans, n, kl, ku, nrhs, ab_plus, ldab, af_w, ldafb, ipiv, equed, r, c, b_plus, ldb, x_plus, ldx,  &
        rcond, ferr, berr, work, rwork, info_fd)
        if (info_fd /= 0) stop 0
        ab_minus = ab_orig - h * dab_orig(idir, :, :)
        b_minus = b_orig - h * bd_orig(idir, :, :)
        af_w = (0.0e0, 0.0e0)
        equed = 'N'
        call cgbsvx(fact, trans, n, kl, ku, nrhs, ab_minus, ldab, af_w, ldafb, ipiv, equed, r, c, b_minus, ldb, x_minus,  &
        ldx, rcond, ferr, berr, work, rwork, info_fd)
        if (info_fd /= 0) stop 0
        central_diff = (x_plus(i, ir) - x_minus(i, ir)) / (2.0e0 * h)
        if (abs(bd(idir, i, ir)) > 1.0e-6) then
          rel_err = abs(central_diff - bd(idir, i, ir)) / abs(bd(idir, i, ir))
        else
          rel_err = abs(central_diff - bd(idir, i, ir))
        end if
        max_err = max(max_err, rel_err)
        if (rel_err > 5.0e-1) stop 1
      end do
    end do
  end do

  write (*, '(1x,a,es12.4)') 'Max relative error (dX): ', max_err
  end do
  write (*, '(1x,a)') 'PASS.'
end program test_cgbsvx_dv
