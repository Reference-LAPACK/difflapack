! Reverse test for DGBSVX_B (DGBSVX AB storage); TRANS='N' and 'T'.
program test_dgbsvx_b
  use lapack_linear_test_helpers, only: lapack_strict_check_dgbsv
  implicit none

  integer, parameter :: n = 8, kl = 2, ku = 1, nrhs = 2
  integer, parameter :: ldab = kl + ku + 1, ldafb = 2 * kl + ku + 1, ldx = n, ldb = n, ldab_trf = ldafb
  double precision, parameter :: h = 1.0d-6
  character(len=1), parameter :: fact = 'N'
  character(len=1) :: trans
  character(len=1) :: trans_values(2)
  integer :: trans_idx

  integer, parameter :: strict_mat_max_try = 128
  integer :: strict_try, info, info_fd, i, j, ir, ilo, ihi, kd, kdt
  integer :: ipiv(n), iwork(n), iseed(4)
  logical :: strict_ok
  double precision :: rval(1), vjp_ad, vjp_fd, j_plus, j_minus, rel_err
  double precision :: ab(ldab, n), afb(ldafb, n), b(ldb, nrhs), x(ldx, nrhs)
  double precision :: adb(ldafb, n), bdb(ldb, nrhs), x_bar(ldb, nrhs)
  double precision :: ab_orig(ldab, n), b_orig(ldb, nrhs), ab_dir(ldab, n), b_dir(ldb, nrhs)
  double precision :: ab_trf(ldab_trf, n), r(n), c(n), work(3 * n), ferr(nrhs), berr(nrhs), rcond
  double precision :: ab_plus(ldab, n), ab_minus(ldab, n), b_plus(ldb, nrhs), b_minus(ldb, nrhs)
  double precision :: af_w(ldafb, n), x_fd(ldx, nrhs)
  character(len=1) :: equed

  external :: dgbsvx, dgbsvx_b
  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
    end subroutine
  end interface

  strict_ok = .false.
  do strict_try = 1, strict_mat_max_try
    iseed = (/2920, MOD(80+(42 + strict_try - 1)*7, 4096), MOD(2013+(42 + strict_try - 1)*13, 4096), 2*MOD(1112+(42 + strict_try - 1)*19, 2048)+1/)
    ab_orig = 0.0d0
    do j = 1, n
      ilo = max(1, j - ku)
      ihi = min(n, j + kl)
      do i = ilo, ihi
        if (i /= j) then
          call dlarnv(1, iseed, 1, rval)
          kd = ku + 1 + i - j
          ab_orig(kd, j) = (rval(1) * 2.0d0 - 1.0d0) * 0.15d0
        end if
      end do
      kd = ku + 1
      ab_orig(kd, j) = ab_orig(kd, j) + 4.0d0 * dble(n)
    end do
    do j = 1, n
      ilo = max(1, j - ku)
      ihi = min(n, j + kl)
      do i = ilo, ihi
        call dlarnv(1, iseed, 1, rval)
        kd = ku + 1 + i - j
        ab_dir(kd, j) = (rval(1) * 2.0d0 - 1.0d0) * 0.05d0
      end do
    end do
    do ir = 1, nrhs
      do i = 1, n
        call dlarnv(1, iseed, 1, rval)
        b_orig(i, ir) = rval(1) * 2.0d0 - 1.0d0
      end do
    end do
    do ir = 1, nrhs
      do i = 1, n
        call dlarnv(1, iseed, 1, rval)
        b_dir(i, ir) = rval(1) * 2.0d0 - 1.0d0
      end do
    end do
    do ir = 1, nrhs
      do i = 1, n
        call dlarnv(1, iseed, 1, rval)
        x_bar(i, ir) = rval(1) * 2.0d0 - 1.0d0
      end do
    end do
    ab_trf = 0.0d0
    do j = 1, n
      ilo = max(1, j - ku)
      ihi = min(n, j + kl)
      do i = ilo, ihi
        kd = ku + 1 + i - j
        kdt = kl + ku + 1 + i - j
        ab_trf(kdt, j) = ab_orig(kd, j)
      end do
    end do
    strict_ok = lapack_strict_check_dgbsv(n, kl, ku, ab_trf, ldab_trf)
    if (strict_ok) exit
  end do
  if (.not. strict_ok) stop 1

  trans_values(1) = 'N'
  trans_values(2) = 'T'
  do trans_idx = 1, 2
    trans = trans_values(trans_idx)
    write (*, *) 'Case: TRANS=', trans

  ab = ab_orig
  afb = 0.0d0
  b = b_orig
  equed = 'N'
  call dgbsvx(fact, trans, n, kl, ku, nrhs, ab, ldab, afb, ldafb, ipiv, equed, r, c, b, ldb, x, ldx, rcond, ferr, berr, &
      work, iwork, info)
  if (info /= 0) stop 0

  bdb = x_bar
  call dgbsvx_b(trans, n, kl, ku, nrhs, afb, adb, ldafb, ipiv, x, bdb, ldx, ldb, info)
  if (info /= 0) stop 0

  vjp_ad = 0.0d0
  do j = 1, n
    ilo = max(1, j - ku)
    ihi = min(n, j + kl)
    do i = ilo, ihi
      kd = ku + 1 + i - j
      vjp_ad = vjp_ad + adb(kd, j) * ab_dir(kd, j)
    end do
  end do
  do ir = 1, nrhs
    do i = 1, n
      vjp_ad = vjp_ad + bdb(i, ir) * b_dir(i, ir)
    end do
  end do

  ab_plus = ab_orig + h * ab_dir
  b_plus = b_orig + h * b_dir
  af_w = 0.0d0
  equed = 'N'
  call dgbsvx(fact, trans, n, kl, ku, nrhs, ab_plus, ldab, af_w, ldafb, ipiv, equed, r, c, b_plus, ldb, x_fd, ldx, rcond, &
      ferr, berr, work, iwork, info_fd)
  if (info_fd /= 0) stop 0
  j_plus = 0.0d0
  do ir = 1, nrhs
    do i = 1, n
      j_plus = j_plus + x_fd(i, ir) * x_bar(i, ir)
    end do
  end do

  ab_minus = ab_orig - h * ab_dir
  b_minus = b_orig - h * b_dir
  af_w = 0.0d0
  equed = 'N'
  call dgbsvx(fact, trans, n, kl, ku, nrhs, ab_minus, ldab, af_w, ldafb, ipiv, equed, r, c, b_minus, ldb, x_fd, ldx, &
      rcond, ferr, berr, work, iwork, info_fd)
  if (info_fd /= 0) stop 0
  j_minus = 0.0d0
  do ir = 1, nrhs
    do i = 1, n
      j_minus = j_minus + x_fd(i, ir) * x_bar(i, ir)
    end do
  end do

  vjp_fd = (j_plus - j_minus) / (2.0d0 * h)
  rel_err = abs(vjp_fd - vjp_ad) / max(abs(vjp_ad), abs(vjp_fd), 1.0d-12)
  write (*, '(1x,a,es12.4)') 'Relative error (VJP vs FD): ', rel_err
  if (rel_err > 1.0d-3) stop 1
  write (*, '(1x,a)') 'PASS (this TRANS).'
  end do
  write (*, '(1x,a)') 'PASS.'
end program test_dgbsvx_b
