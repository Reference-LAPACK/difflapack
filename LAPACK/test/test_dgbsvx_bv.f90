! Vector reverse test for DGBSVX_BV; TRANS='N' and 'T'.
program test_dgbsvx_bv
  use lapack_linear_test_helpers, only: lapack_strict_check_dgbsv
  implicit none

  integer, parameter :: n = 8, kl = 2, ku = 1, nrhs = 2, ndir = 3
  integer, parameter :: ldab = kl + ku + 1, ldafb = 2 * kl + ku + 1, ldx = n, ldb = n, ldab_trf = ldafb
  double precision, parameter :: h = 1.0d-6, fail_tol = 3.0d-2
  character(len=1), parameter :: fact = 'N'
  character(len=1) :: trans
  character(len=1) :: trans_values(2)
  integer :: trans_idx

  integer, parameter :: strict_mat_max_try = 128
  integer :: strict_try, info, info_fd, i, j, ir, ilo, ihi, kd, kdt, idir
  integer :: ipiv(n), iwork(n), iseed(4)
  logical :: strict_ok, suite_ok
  double precision :: rval(1), err_a, err_b, max_err_ab, max_err_fd, vjp_ad, vjp_fd, j_plus, j_minus
  double precision :: max_err
  double precision :: abs_err, abs_ref, rel_err
  double precision :: ab(ldab, n), afb(ldafb, n), b(ldb, nrhs), x(ldx, nrhs)
  double precision :: adb_bv(ndir, ldafb, n), adb_ref(ldafb, n), bdb(ndir, ldb, nrhs), b_wrk(ldb, nrhs)
  double precision :: x_bar(ndir, ldb, nrhs), ab_orig(ldab, n), b_orig(ldb, nrhs)
  double precision :: ab_dir(ldab, n), b_dir(ldb, nrhs), ab_trf(ldab_trf, n)
  double precision :: r(n), c(n), work(3 * n), ferr(nrhs), berr(nrhs), rcond
  double precision :: ab_plus(ldab, n), ab_minus(ldab, n), b_plus(ldb, nrhs), b_minus(ldb, nrhs)
  double precision :: af_w(ldafb, n), x_fd(ldx, nrhs)
  character(len=1) :: equed

  external :: dgbsvx, dgbsvx_b, dgbsvx_bv
  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
    end subroutine
  end interface

  max_err = 0.0d0
  write (*, '(1x,a)') '========================================'
  write (*, '(1x,a)') 'Testing DGBSVX_BV (vector reverse)'
  write (*, '(1x,a)') '========================================'
  strict_ok = .false.
  do strict_try = 1, strict_mat_max_try
    iseed = (/579, MOD(1748+(42 + strict_try - 1)*7, 4096), MOD(467+(42 + strict_try - 1)*13, 4096), 2*MOD(1068+(42 + strict_try - 1)*19, 2048)+1/)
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
    do ir = 1, nrhs
      do i = 1, n
        call dlarnv(1, iseed, 1, rval)
        b_orig(i, ir) = rval(1) * 2.0d0 - 1.0d0
      end do
    end do
    do idir = 1, ndir
      do ir = 1, nrhs
        do i = 1, n
          call dlarnv(1, iseed, 1, rval)
          x_bar(idir, i, ir) = rval(1) * 2.0d0 - 1.0d0
        end do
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
    suite_ok = .true.

  ab = ab_orig
  afb = 0.0d0
  b = b_orig
  equed = 'N'
  call dgbsvx(fact, trans, n, kl, ku, nrhs, ab, ldab, afb, ldafb, ipiv, equed, r, c, b, ldb, x, ldx, rcond, ferr, berr, &
      work, iwork, info)
  if (info /= 0) stop 0

  bdb = x_bar
  call dgbsvx_bv(trans, n, kl, ku, nrhs, afb, adb_bv, ldafb, ipiv, x, bdb, ldx, ldb, ndir, info)
  if (info /= 0) stop 1

  max_err_ab = 0.0d0
  do idir = 1, ndir
    b_wrk(:, :) = x_bar(idir, :, :)
    call dgbsvx_b(trans, n, kl, ku, nrhs, afb, adb_ref, ldafb, ipiv, x, b_wrk, ldx, ldb, info)
    if (info /= 0) stop 1
    err_a = 0.0d0
    do j = 1, n
      ilo = max(1, j - ku)
      ihi = min(n, j + kl)
      do i = ilo, ihi
        kd = ku + 1 + i - j
        err_a = max(err_a, abs(adb_bv(idir, kd, j) - adb_ref(kd, j)))
      end do
    end do
    err_b = 0.0d0
    do ir = 1, nrhs
      do i = 1, n
        err_b = max(err_b, abs(bdb(idir, i, ir) - b_wrk(i, ir)))
      end do
    end do
    max_err_ab = max(max_err_ab, err_a, err_b)
  end do
  if (max_err_ab > fail_tol) suite_ok = .false.
  max_err = max(max_err, max_err_ab)

  max_err_fd = 0.0d0
  do idir = 1, ndir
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
        b_dir(i, ir) = rval(1) * 2.0d0 - 1.0d0
      end do
    end do

    b_wrk(:, :) = x_bar(idir, :, :)
    call dgbsvx_b(trans, n, kl, ku, nrhs, afb, adb_ref, ldafb, ipiv, x, b_wrk, ldx, ldb, info)
    if (info /= 0) stop 0
    bdb(idir, :, :) = b_wrk(:, :)

    vjp_ad = 0.0d0
    do j = 1, n
      ilo = max(1, j - ku)
      ihi = min(n, j + kl)
      do i = ilo, ihi
        kd = ku + 1 + i - j
        vjp_ad = vjp_ad + adb_ref(kd, j) * ab_dir(kd, j)
      end do
    end do
    do ir = 1, nrhs
      do i = 1, n
        vjp_ad = vjp_ad + bdb(idir, i, ir) * b_dir(i, ir)
      end do
    end do

    ab_plus = ab_orig + h * ab_dir
    b_plus = b_orig + h * b_dir
    af_w = 0.0d0
    equed = 'N'
    call dgbsvx(fact, trans, n, kl, ku, nrhs, ab_plus, ldab, af_w, ldafb, ipiv, equed, r, c, b_plus, ldb, x_fd, ldx, &
        rcond, ferr, berr, work, iwork, info_fd)
    if (info_fd /= 0) stop 0
    j_plus = 0.0d0
    do ir = 1, nrhs
      do i = 1, n
        j_plus = j_plus + x_fd(i, ir) * x_bar(idir, i, ir)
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
        j_minus = j_minus + x_fd(i, ir) * x_bar(idir, i, ir)
      end do
    end do
    vjp_fd = (j_plus - j_minus) / (2.0d0 * h)
    abs_err = abs(vjp_fd - vjp_ad)
    abs_ref = max(abs(vjp_ad), abs(vjp_fd), 1.0d-12)
    max_err_fd = max(max_err_fd, abs_err / abs_ref)
  end do
  if (max_err_fd > fail_tol) suite_ok = .false.
  max_err = max(max_err, max_err_fd)

  if (.not. suite_ok) stop 1
  end do
  write (*, '(1x,a,es12.4)') 'Max relative error (BV vs B + FD): ', max_err
  write (*, '(1x,a)') 'All tests completed successfully.'
end program test_dgbsvx_bv
