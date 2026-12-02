! Vector forward for CPBSVX_DV.
program test_cpbsvx_dv
  use lapack_linear_test_helpers, only: lapack_strict_check_cpbsvx
  implicit none

  integer, parameter :: n = 10, kd = 2, nrhs = 2, ndir = 2
  integer, parameter :: ldab = kd + 1, ldafb = ldab, ldx = n, ldb = n
  real, parameter :: h = 1.0e-4
  character(len=1), parameter :: fact = 'N'
  character(len=1) :: uplo
  character(len=1) :: uplo_values(2)
  integer :: uplo_idx
  complex :: ab_temp(ldab, n)
  complex :: dab_temp(ndir, ldab, n)

  integer, parameter :: strict_mat_max_try = 128
  integer :: strict_try, info, info_fd, i, ir, jj, ii, kr, idir
  integer :: iseed(4)
  logical :: strict_ok
  real :: rr(1), ri(1), max_err, rel_err
  complex :: ab(ldab, n), afb(ldafb, n), dab(ndir, ldab, n), b(ldb, nrhs), x(ldx, nrhs), bd(ndir, ldb, nrhs)
  complex :: ab_orig(ldab, n), dab_orig(ndir, ldab, n), b_orig(ldb, nrhs), bd_orig(ndir, ldb, nrhs)
  real :: s(n), rwork(n), ferr(nrhs), berr(nrhs), rcond
  complex :: work(3 * n)
  character(len=1) :: equed
  complex :: ab_p(ldab, n), ab_m(ldab, n), b_p(ldb, nrhs), b_m(ldb, nrhs)
  complex :: afb_w(ldafb, n), x_p(ldx, nrhs), x_m(ldx, nrhs)
  complex :: central_diff

  external :: cpbsvx, cpbsvx_dv
  interface
    subroutine slarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      real, intent(out) :: x(*)
    end subroutine
  end interface

  uplo_values(1) = 'L'
  uplo_values(2) = 'U'

  do uplo_idx = 1, 2
    uplo = uplo_values(uplo_idx)

    strict_ok = .false.
    do strict_try = 1, strict_mat_max_try
      iseed = (/1787, MOD(2617+(42 + strict_try - 1)*7, 4096), MOD(3688+(42 + strict_try - 1)*13, 4096), 2*MOD(226+(42 + strict_try - 1)*19, 2048)+1/)
      ab_orig = (0.0e0, 0.0e0)
      do jj = 1, n
        do ii = jj, min(n, jj + kd)
          kr = 1 + ii - jj
          if (ii == jj) then
            call slarnv(1, iseed, 1, rr)
            ab_orig(kr, jj) = cmplx(5.0e0 * real(n) + rr(1) * 0.1e0, 0.0e0, 4)
          else
            call slarnv(1, iseed, 1, rr); call slarnv(1, iseed, 1, ri)
            ab_orig(kr, jj) = cmplx((rr(1) * 2.0e0 - 1.0e0) * 0.2e0, (ri(1) * 2.0e0 - 1.0e0) * 0.2e0, 4)
          end if
        end do
      end do
      dab_orig = (0.0e0, 0.0e0)
      do idir = 1, ndir
        do jj = 1, n
          do ii = jj, min(n, jj + kd)
            call slarnv(1, iseed, 1, rr); call slarnv(1, iseed, 1, ri)
            kr = 1 + ii - jj
            dab_orig(idir, kr, jj) = cmplx((rr(1) * 2.0e0 - 1.0e0) * 0.06e0, (ri(1) * 2.0e0 - 1.0e0) * 0.06e0, 4)
          end do
        end do
      end do
      do ir = 1, nrhs
        do i = 1, n
          call slarnv(1, iseed, 1, rr); call slarnv(1, iseed, 1, ri)
          b_orig(i, ir) = cmplx(rr(1) * 2.0e0 - 1.0e0, ri(1) * 2.0e0 - 1.0e0, 4)
        end do
      end do
      do idir = 1, ndir
        do ir = 1, nrhs
          do i = 1, n
            call slarnv(1, iseed, 1, rr); call slarnv(1, iseed, 1, ri)
            bd_orig(idir, i, ir) = cmplx(rr(1) * 2.0e0 - 1.0e0, ri(1) * 2.0e0 - 1.0e0, 4)
          end do
        end do
      end do
    ! Convert banded storage from L to U format if needed
    if (uplo == 'U') then
      ab_temp = ab_orig
      ab_orig = (0.0e0,0.0e0)
      do jj = 1, n
        do ii = max(1, jj - kd), jj
          ab_orig(kd + 1 + ii - jj, jj) = conjg(ab_temp(1 + jj - ii, ii))
        end do
      end do
      dab_temp = dab_orig
      dab_orig = (0.0e0,0.0e0)
      do idir = 1, ndir
        do jj = 1, n
          do ii = max(1, jj - kd), jj
            dab_orig(idir, kd + 1 + ii - jj, jj) = conjg(dab_temp(idir, 1 + jj - ii, ii))
          end do
        end do
      end do
    end if

      strict_ok = lapack_strict_check_cpbsvx(uplo, n, kd, ab_orig, ldab)
      if (strict_ok) exit
    end do
    if (.not. strict_ok) stop 1

    ab = ab_orig
    afb = (0.0e0, 0.0e0)
    b = b_orig
    dab = dab_orig
    bd = bd_orig
    equed = 'N'
    call cpbsvx_dv(fact, uplo, n, kd, nrhs, ab, ldab, afb, ldafb, dab, equed, s, b, ldb, x, ldx, rcond, ferr, berr, work, &
        rwork, bd, ndir, info)
    if (info /= 0) stop 1

    max_err = 0.0e0
    do idir = 1, ndir
      do ir = 1, nrhs
        do i = 1, n
          ab_p = ab_orig + h * dab_orig(idir, :, :)
          b_p = b_orig + h * bd_orig(idir, :, :)
          afb_w = (0.0e0, 0.0e0)
          equed = 'N'
          call cpbsvx(fact, uplo, n, kd, nrhs, ab_p, ldab, afb_w, ldafb, equed, s, b_p, ldb, x_p, ldx, rcond, ferr, berr, work, &
              rwork, info_fd)
          if (info_fd /= 0) stop 0
          ab_m = ab_orig - h * dab_orig(idir, :, :)
          b_m = b_orig - h * bd_orig(idir, :, :)
          afb_w = (0.0e0, 0.0e0)
          equed = 'N'
          call cpbsvx(fact, uplo, n, kd, nrhs, ab_m, ldab, afb_w, ldafb, equed, s, b_m, ldb, x_m, ldx, rcond, ferr, berr, work, &
              rwork, info_fd)
          if (info_fd /= 0) stop 0
          central_diff = (x_p(i, ir) - x_m(i, ir)) / (2.0e0 * h)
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
    write (*, '(1x,a)') 'PASS.'
  end do  ! uplo loop

end program test_cpbsvx_dv
