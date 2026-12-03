! Test DPBSVX_D vs central FD (FACT='N', UPLO='L').
program test_dpbsvx_d
  use lapack_linear_test_helpers, only: lapack_strict_check_dpbsvx
  implicit none

  integer, parameter :: n = 10, kd = 2, nrhs = 2
  integer, parameter :: ldab = kd + 1, ldafb = ldab, ldx = n, ldb = n
  double precision, parameter :: h = 1.0d-6
  character(len=1), parameter :: fact = 'N'
  character(len=1) :: uplo
  character(len=1) :: uplo_values(2)
  integer :: uplo_idx
  double precision :: ab_temp(ldab, n)
  double precision :: dab_temp(ldab, n)

  integer, parameter :: strict_mat_max_try = 128
  integer :: strict_try
  logical :: strict_ok

  integer :: info, info_fd, i, ir, jj, ii, kr
  integer :: iwork(n), iseed(4)
  double precision :: rval(1)
  double precision :: ab(ldab, n), afb(ldafb, n), b(ldb, nrhs), x(ldx, nrhs)
  double precision :: dab(ldab, n), dab_full(ldab, n), bd(ldb, nrhs)
  double precision :: ab_orig(ldab, n), dab_orig(ldab, n), b_orig(ldb, nrhs), bd_orig(ldb, nrhs)
  double precision :: s(n), work(3 * n), ferr(nrhs), berr(nrhs), rcond
  character(len=1) :: equed
  double precision :: ab_plus(ldab, n), ab_minus(ldab, n), b_plus(ldb, nrhs), b_minus(ldb, nrhs)
  double precision :: afb_w(ldafb, n), x_plus(ldx, nrhs), x_minus(ldx, nrhs)
  double precision :: max_err, rel_err, central_diff

  external :: dpbsvx, dpbsvx_d
  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
    end subroutine
  end interface

  uplo_values(1) = 'L'
  uplo_values(2) = 'U'

  do uplo_idx = 1, 2
    uplo = uplo_values(uplo_idx)

    write (*, '(1x,a)') '========================================'
    write (*, '(1x,a)') 'Testing DPBSVX_D (forward)'
    write (*, '(1x,a)') '========================================'

    strict_ok = .false.
    do strict_try = 1, strict_mat_max_try
      iseed = (/3144, MOD(3319+(42 + strict_try - 1)*7, 4096), MOD(805+(42 + strict_try - 1)*13, 4096), 2*MOD(711+(42 + strict_try - 1)*19, 2048)+1/)

      ab_orig = 0.0d0
      do jj = 1, n
        do ii = jj, min(n, jj + kd)
          kr = 1 + ii - jj
          if (ii == jj) then
            ab_orig(kr, jj) = 5.0d0 * dble(n)
          else
            call dlarnv(1, iseed, 1, rval)
            ab_orig(kr, jj) = (rval(1) * 2.0d0 - 1.0d0) * 0.2d0
          end if
        end do
      end do

      dab_orig = 0.0d0
      do jj = 1, n
        do ii = jj, min(n, jj + kd)
          call dlarnv(1, iseed, 1, rval)
          kr = 1 + ii - jj
          dab_orig(kr, jj) = (rval(1) * 2.0d0 - 1.0d0) * 0.06d0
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
          bd_orig(i, ir) = rval(1) * 2.0d0 - 1.0d0
        end do
      end do

    ! Convert banded storage from L to U format if needed
    if (uplo == 'U') then
      ab_temp = ab_orig
      ab_orig = 0.0d0
      do jj = 1, n
        do ii = max(1, jj - kd), jj
          ab_orig(kd + 1 + ii - jj, jj) = ab_temp(1 + jj - ii, ii)
        end do
      end do
      dab_temp = dab_orig
      dab_orig = 0.0d0
      do jj = 1, n
        do ii = max(1, jj - kd), jj
          dab_orig(kd + 1 + ii - jj, jj) = dab_temp(1 + jj - ii, ii)
        end do
      end do
    end if

      strict_ok = lapack_strict_check_dpbsvx(uplo, n, kd, ab_orig, ldab)
      if (strict_ok) exit
    end do
    if (.not. strict_ok) then
      write (*, *) 'FAIL: strict matrix check (DPBSVX) exhausted tries'
      stop 1
    end if

    ab = ab_orig
    afb = 0.0d0
    b = b_orig
    equed = 'N'
    call dpbsvx(fact, uplo, n, kd, nrhs, ab, ldab, afb, ldafb, equed, s, b, ldb, x, ldx, rcond, ferr, berr, work, iwork, info)
    if (info /= 0) then
      write (*, *) 'ERROR: DPBSVX returned info = ', info
      stop 1
    end if

    dab_full = dab_orig
    bd = bd_orig
    call dpbsvx_d(uplo, n, kd, nrhs, ab, dab_full, ldab, afb, ldafb, x, ldx, bd, ldb, info)
    if (info /= 0) then
      write (*, *) 'ERROR: DPBSVX_D returned info = ', info
      stop 1
    end if

    max_err = 0.0d0
    do ir = 1, nrhs
      do i = 1, n
        ab_plus = ab_orig + h * dab_orig
        b_plus = b_orig + h * bd_orig
        afb_w = 0.0d0
        equed = 'N'
        call dpbsvx(fact, uplo, n, kd, nrhs, ab_plus, ldab, afb_w, ldafb, equed, s, b_plus, ldb, x_plus, ldx, rcond, ferr, berr, &
            work, iwork, info_fd)
        if (info_fd /= 0) then
          write (*, *) 'SKIP: DPBSVX (+h) info = ', info_fd
          stop 0
        end if

        ab_minus = ab_orig - h * dab_orig
        b_minus = b_orig - h * bd_orig
        afb_w = 0.0d0
        equed = 'N'
        call dpbsvx(fact, uplo, n, kd, nrhs, ab_minus, ldab, afb_w, ldafb, equed, s, b_minus, ldb, x_minus, ldx, rcond, ferr, &
            berr, work, iwork, info_fd)
        if (info_fd /= 0) then
          write (*, *) 'SKIP: DPBSVX (-h) info = ', info_fd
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
          write (*, *) 'FAIL: rel_err at (i,ir)=', i, ir, rel_err
          stop 1
        end if
      end do
    end do

    write (*, '(1x,a,es12.4)') 'Max relative error (dX): ', max_err
  end do  ! uplo loop

  write (*, '(1x,a)') 'All tests completed successfully.'
end program test_dpbsvx_d
