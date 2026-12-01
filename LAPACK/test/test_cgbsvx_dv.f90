! Vector forward test for CGBSVX_DV (CGBSVX AB storage); TRANS='N' and 'T'.
program test_cgbsvx_dv
  use lapack_linear_test_helpers, only: lapack_strict_check_cgbsv
  implicit none

  integer, parameter :: n = 8, kl = 2, ku = 1, nrhs = 2, ndir = 2
  integer, parameter :: ldab = kl + ku + 1, ldafb = 2 * kl + ku + 1, ldx = n, ldb = n, ldab_trf = ldafb
  real, parameter :: h = 1.0e-3
  character(len=1), parameter :: fact = 'N'
  character(len=1) :: trans
  character(len=1) :: trans_values(2)
  integer :: trans_idx

  integer, parameter :: strict_mat_max_try = 128
  integer :: strict_try, info, info_fd, i, j, ir, ilo, ihi, kd, kdt, idir
  integer :: ipiv(n), seed_array(33)
  logical :: strict_ok
  real :: rr, ri
  complex :: ab(ldab, n), afb(ldafb, n), b(ldb, nrhs), x(ldx, nrhs)
  complex :: dab(ndir, ldab, n), bd(ndir, ldb, nrhs)
  complex :: ab_orig(ldab, n), dab_orig(ndir, ldab, n), b_orig(ldb, nrhs), bd_orig(ndir, ldb, nrhs)
  complex :: ab_trf(ldab_trf, n)
  real :: r(n), c(n), rwork(n), rcond, ferr(nrhs), berr(nrhs)
  complex :: work(2 * n)
  character(len=1) :: equed
  complex :: ab_plus(ldab, n), ab_minus(ldab, n), b_plus(ldb, nrhs), b_minus(ldb, nrhs)
  complex :: af_w(ldafb, n), x_plus(ldx, nrhs), x_minus(ldx, nrhs)
  complex :: central_diff
  real :: rel_err, max_err

  external :: cgbsvx, cgbsvx_dv

  write (*, '(1x,a)') 'Testing CGBSVX_DV'
  strict_ok = .false.
  do strict_try = 1, strict_mat_max_try
    seed_array = 42 + strict_try - 1
    call random_seed(put=seed_array)
    ab_orig = (0.0e0, 0.0e0)
    do j = 1, n
      ilo = max(1, j - ku)
      ihi = min(n, j + kl)
      do i = ilo, ihi
        if (i /= j) then
          call random_number(rr)
          call random_number(ri)
          kd = ku + 1 + i - j
          ab_orig(kd, j) = cmplx((rr * 2.0e0 - 1.0e0) * 0.15e0, (ri * 2.0e0 - 1.0e0) * 0.15e0, 4)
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
          call random_number(rr)
          call random_number(ri)
          kd = ku + 1 + i - j
          dab_orig(idir, kd, j) = cmplx((rr * 2.0e0 - 1.0e0) * 0.05e0, (ri * 2.0e0 - 1.0e0) * 0.05e0, 4)
        end do
      end do
    end do
    do ir = 1, nrhs
      do i = 1, n
        call random_number(rr)
        call random_number(ri)
        b_orig(i, ir) = cmplx(rr * 2.0e0 - 1.0e0, ri * 2.0e0 - 1.0e0, 4)
      end do
    end do
    do idir = 1, ndir
      do ir = 1, nrhs
        do i = 1, n
          call random_number(rr)
          call random_number(ri)
          bd_orig(idir, i, ir) = cmplx(rr * 2.0e0 - 1.0e0, ri * 2.0e0 - 1.0e0, 4)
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
  trans_values(2) = 'T'
  do trans_idx = 1, 2
    trans = trans_values(trans_idx)
    write (*, *) 'Case: TRANS=', trans

  ab = ab_orig
  afb = (0.0e0, 0.0e0)
  b = b_orig
  dab = dab_orig
  bd = bd_orig
  equed = 'N'
  call cgbsvx_dv(fact, trans, n, kl, ku, nrhs, ab, ldab, afb, ldafb, dab, ipiv, equed, r, c, b, ldb, x, ldx, rcond, ferr, &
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
        call cgbsvx(fact, trans, n, kl, ku, nrhs, ab_plus, ldab, af_w, ldafb, ipiv, equed, r, c, b_plus, ldb, x_plus, ldx, &
            rcond, ferr, berr, work, rwork, info_fd)
        if (info_fd /= 0) stop 0
        ab_minus = ab_orig - h * dab_orig(idir, :, :)
        b_minus = b_orig - h * bd_orig(idir, :, :)
        af_w = (0.0e0, 0.0e0)
        equed = 'N'
        call cgbsvx(fact, trans, n, kl, ku, nrhs, ab_minus, ldab, af_w, ldafb, ipiv, equed, r, c, b_minus, ldb, x_minus, &
            ldx, rcond, ferr, berr, work, rwork, info_fd)
        if (info_fd /= 0) stop 0
        central_diff = (x_plus(i, ir) - x_minus(i, ir)) / (2.0e0 * h)
        if (abs(bd(idir, i, ir)) > 1.0e-6) then
          rel_err = abs(central_diff - bd(idir, i, ir)) / abs(bd(idir, i, ir))
        else
          rel_err = abs(central_diff - bd(idir, i, ir))
        end if
        max_err = max(max_err, rel_err)
        if (rel_err > 3.0e-1) stop 1
      end do
    end do
  end do

  write (*, '(1x,a,es12.4)') 'Max relative error (dX): ', max_err
  end do
  write (*, '(1x,a)') 'PASS.'
end program test_cgbsvx_dv
