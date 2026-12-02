! Test ZGBSVX_D vs central FD (FACT='N'; TRANS='N' and 'C').
! AB uses ZGBSVX storage AB(KU+1+i-j,j); strict check converts to ZGBTRF layout.
program test_zgbsvx_d
  use lapack_linear_test_helpers, only: lapack_strict_check_zgbsv
  implicit none

  integer, parameter :: n = 8, kl = 2, ku = 1, nrhs = 2
  integer, parameter :: ldab = kl + ku + 1, ldafb = 2 * kl + ku + 1, ldx = n, ldb = n
  integer, parameter :: ldab_trf = 2 * kl + ku + 1
  double precision, parameter :: h = 1.0d-6
  character(len=1), parameter :: fact = 'N'
  character(len=1) :: trans
  character(len=1) :: trans_values(2)
  integer :: trans_idx

  integer, parameter :: strict_mat_max_try = 128
  integer :: strict_try
  logical :: strict_ok

  integer :: info, info_fd, i, j, ir, ilo, ihi, kd, kdt
  integer :: ipiv(n), iseed(4)
  double precision :: rwork(n)
  double precision :: rr(1), ri(1)
  double complex :: ab(ldab, n), afb(ldafb, n), b(ldb, nrhs), x(ldx, nrhs)
  double complex :: dab(ldab, n), dab_full(ldab, n), bd(ldb, nrhs)
  double complex :: ab_orig(ldab, n), dab_orig(ldab, n), b_orig(ldb, nrhs), bd_orig(ldb, nrhs)
  double complex :: ab_trf(ldab_trf, n)
  double complex :: work(2 * n)
  double precision :: r(n), c(n), ferr(nrhs), berr(nrhs), rcond
  character(len=1) :: equed
  double complex :: ab_plus(ldab, n), ab_minus(ldab, n), b_plus(ldb, nrhs), b_minus(ldb, nrhs)
  double complex :: afb_w(ldafb, n), x_plus(ldx, nrhs), x_minus(ldx, nrhs)
  double complex :: central_diff
  double precision :: max_err, rel_err

  external :: zgbsvx, zgbsvx_d
  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
    end subroutine
  end interface

  write (*, '(1x,a)') '========================================'
  write (*, '(1x,a)') 'Testing ZGBSVX_D (forward)'
  write (*, '(1x,a)') '========================================'

  trans_values(1) = 'N'
  trans_values(2) = 'C'

  strict_ok = .false.
  do strict_try = 1, strict_mat_max_try
    iseed = (/2777, MOD(1455+(42 + strict_try - 1)*7, 4096), MOD(814+(42 + strict_try - 1)*13, 4096), 2*MOD(826+(42 + strict_try - 1)*19, 2048)+1/)

    ab_orig = (0.0d0, 0.0d0)
    do j = 1, n
      ilo = max(1, j - ku)
      ihi = min(n, j + kl)
      do i = ilo, ihi
        if (i /= j) then
          call dlarnv(1, iseed, 1, rr)
          call dlarnv(1, iseed, 1, ri)
          kd = ku + 1 + i - j
          ab_orig(kd, j) = dcmplx((rr(1) * 2.0d0 - 1.0d0) * 0.15d0, (ri(1) * 2.0d0 - 1.0d0) * 0.15d0)
        end if
      end do
      kd = ku + 1
      ab_orig(kd, j) = ab_orig(kd, j) + dcmplx(4.0d0 * dble(n), 0.0d0)
    end do

    dab_orig = (0.0d0, 0.0d0)
    do j = 1, n
      ilo = max(1, j - ku)
      ihi = min(n, j + kl)
      do i = ilo, ihi
        call dlarnv(1, iseed, 1, rr)
        call dlarnv(1, iseed, 1, ri)
        kd = ku + 1 + i - j
        dab_orig(kd, j) = dcmplx((rr(1) * 2.0d0 - 1.0d0) * 0.05d0, (ri(1) * 2.0d0 - 1.0d0) * 0.05d0)
      end do
    end do

    do ir = 1, nrhs
      do i = 1, n
        call dlarnv(1, iseed, 1, rr)
        call dlarnv(1, iseed, 1, ri)
        b_orig(i, ir) = dcmplx(rr(1) * 2.0d0 - 1.0d0, ri(1) * 2.0d0 - 1.0d0)
      end do
    end do

    do ir = 1, nrhs
      do i = 1, n
        call dlarnv(1, iseed, 1, rr)
        call dlarnv(1, iseed, 1, ri)
        bd_orig(i, ir) = dcmplx(rr(1) * 2.0d0 - 1.0d0, ri(1) * 2.0d0 - 1.0d0)
      end do
    end do

    ab_trf = (0.0d0, 0.0d0)
    do j = 1, n
      ilo = max(1, j - ku)
      ihi = min(n, j + kl)
      do i = ilo, ihi
        kd = ku + 1 + i - j
        kdt = kl + ku + 1 + i - j
        ab_trf(kdt, j) = ab_orig(kd, j)
      end do
    end do
    strict_ok = lapack_strict_check_zgbsv(n, kl, ku, ab_trf, ldab_trf)
    if (strict_ok) exit
  end do
  if (.not. strict_ok) then
    write (*, *) 'FAIL: strict matrix check (ZGBSVX/ZGBSV) exhausted tries'
    stop 1
  end if

  do trans_idx = 1, 2
    trans = trans_values(trans_idx)
    write (*, *) 'Case: TRANS=', trans

    ab = ab_orig
    afb = (0.0d0, 0.0d0)
    b = b_orig
    equed = 'N'
    call zgbsvx(fact, trans, n, kl, ku, nrhs, ab, ldab, afb, ldafb, ipiv, equed, r, c, b, ldb, x, ldx,  &
        rcond, ferr, berr, work, rwork, info)
    if (info /= 0) then
      write (*, *) 'ERROR: ZGBSVX returned info = ', info
      stop 1
    end if

    dab_full = dab_orig
    bd = bd_orig
    call zgbsvx_d(trans, n, kl, ku, nrhs, ab, dab_full, ldab, afb, ldafb, ipiv, x, ldx, bd, ldb, info)
    if (info /= 0) then
      write (*, *) 'ERROR: ZGBSVX_D returned info = ', info
      stop 1
    end if

    max_err = 0.0d0
    do ir = 1, nrhs
      do i = 1, n
        ab_plus = ab_orig + h * dab_orig
        b_plus = b_orig + h * bd_orig
        afb_w = (0.0d0, 0.0d0)
        equed = 'N'
        call zgbsvx(fact, trans, n, kl, ku, nrhs, ab_plus, ldab, afb_w, ldafb, ipiv, equed, r, c, b_plus, ldb,  &
        x_plus, ldx, rcond, ferr, berr, work, rwork, info_fd)
        if (info_fd /= 0) then
          write (*, *) 'SKIP: ZGBSVX (+h) info = ', info_fd
          stop 0
        end if

        ab_minus = ab_orig - h * dab_orig
        b_minus = b_orig - h * bd_orig
        afb_w = (0.0d0, 0.0d0)
        equed = 'N'
        call zgbsvx(fact, trans, n, kl, ku, nrhs, ab_minus, ldab, afb_w, ldafb, ipiv, equed, r, c, b_minus, ldb,  &
        x_minus, ldx, rcond, ferr, berr, work, rwork, info_fd)
        if (info_fd /= 0) then
          write (*, *) 'SKIP: ZGBSVX (-h) info = ', info_fd
          stop 0
        end if

        central_diff = (x_plus(i, ir) - x_minus(i, ir)) / (2.0d0 * h)
        if (abs(bd(i, ir)) > 1.0d-10) then
          rel_err = abs(central_diff - bd(i, ir)) / abs(bd(i, ir))
        else
          rel_err = abs(central_diff - bd(i, ir))
        end if
        max_err = max(max_err, rel_err)
        if (rel_err > 5.0d-3) then
          write (*, *) 'FAIL: rel_err at TRANS,(i,ir)=', trans, i, ir, rel_err
          stop 1
        end if
      end do
    end do

    write (*, '(1x,a,es12.4)') 'Max relative error (dX): ', max_err
  end do

  write (*, '(1x,a)') 'All tests completed successfully.'
end program test_zgbsvx_d
