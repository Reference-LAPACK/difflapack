! Vector forward test for SPBSV_DV vs central FD.
program test_spbsv_dv
  use lapack_linear_test_helpers, only: lapack_strict_check_spbsv
  implicit none

  integer, parameter :: n = 10, kd = 2, nrhs = 2, ndir = 2
  integer, parameter :: ldab = kd + 1
  integer, parameter :: ldb = n
  real, parameter :: h = 1.0e-3

  character(len=1) :: uplo
  character(len=1) :: uplo_values(2)
  integer :: uplo_idx
  real :: ab_temp(ldab, n)
  real :: dab_temp(ndir, ldab, n)

  integer, parameter :: strict_mat_max_try = 128
  integer :: strict_try
  logical :: strict_ok

  integer :: info, info_fd, i, ir, idir, jj, ii, kr
  integer :: iseed(4)
  real :: rval(1)

  real :: ab(ldab, n), b(ldb, nrhs)
  real :: ab_orig(ldab, n), b_orig(ldb, nrhs)
  real :: dab(ndir, ldab, n), dab_orig(ndir, ldab, n)
  real :: bd(ndir, ldb, nrhs), bd_orig(ndir, ldb, nrhs)
  real :: ab_plus(ldab, n), ab_minus(ldab, n)
  real :: b_plus(ldb, nrhs), b_minus(ldb, nrhs)
  real :: central_diff, rel_err, max_err

  external :: spbsv, spbsv_dv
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

    write (*, '(1x,a)') '========================================'
    write (*, '(1x,a)') 'Testing SPBSV_DV (vector forward)'
    write (*, '(1x,a)') '========================================'

    strict_ok = .false.
    do strict_try = 1, strict_mat_max_try
      iseed = (/1617, MOD(2954+(42 + strict_try - 1)*7, 4096), MOD(3948+(42 + strict_try - 1)*13, 4096), 2*MOD(1482+(42 + strict_try - 1)*19, 2048)+1/)

      ab_orig = 0.0e0
      do jj = 1, n
        do ii = jj, min(n, jj + kd)
          kr = 1 + ii - jj
          if (ii == jj) then
            ab_orig(kr, jj) = 5.0e0 * real(n)
          else
            call slarnv(1, iseed, 1, rval)
            ab_orig(kr, jj) = (rval(1) * 2.0e0 - 1.0e0) * 0.2e0
          end if
        end do
      end do

      dab_orig = 0.0e0
      do idir = 1, ndir
        do jj = 1, n
          do ii = jj, min(n, jj + kd)
            call slarnv(1, iseed, 1, rval)
            kr = 1 + ii - jj
            dab_orig(idir, kr, jj) = (rval(1) * 2.0e0 - 1.0e0) * 0.06e0
          end do
        end do
        do ir = 1, nrhs
          do i = 1, n
            call slarnv(1, iseed, 1, rval)
            bd_orig(idir, i, ir) = rval(1) * 2.0e0 - 1.0e0
          end do
        end do
      end do

      do ir = 1, nrhs
        do i = 1, n
          call slarnv(1, iseed, 1, rval)
          b_orig(i, ir) = rval(1) * 2.0e0 - 1.0e0
        end do
      end do

    ! Convert banded storage from L to U format if needed
    if (uplo == 'U') then
      ab_temp = ab_orig
      ab_orig = 0.0e0
      do jj = 1, n
        do ii = max(1, jj - kd), jj
          ab_orig(kd + 1 + ii - jj, jj) = ab_temp(1 + jj - ii, ii)
        end do
      end do
      dab_temp = dab_orig
      dab_orig = 0.0e0
      do idir = 1, ndir
        do jj = 1, n
          do ii = max(1, jj - kd), jj
            dab_orig(idir, kd + 1 + ii - jj, jj) = dab_temp(idir, 1 + jj - ii, ii)
          end do
        end do
      end do
    end if

      strict_ok = lapack_strict_check_spbsv(uplo, n, kd, ab_orig, ldab)
      if (strict_ok) exit
    end do
    if (.not. strict_ok) then
      write (*, *) 'FAIL: strict matrix check (SPBSV) exhausted tries'
      stop 1
    end if

    ab = ab_orig
    b = b_orig
    dab = dab_orig
    bd = bd_orig
    call spbsv_dv(uplo, n, kd, nrhs, ab, dab, ldab, b, bd, ldb, info, ndir)
    if (info /= 0) then
      write (*, *) 'ERROR: SPBSV_DV returned info = ', info
      stop 1
    end if

    max_err = 0.0e0
    do idir = 1, ndir
      do ir = 1, nrhs
        do i = 1, n
          ab_plus = ab_orig + h * dab_orig(idir, :, :)
          b_plus = b_orig + h * bd_orig(idir, :, :)
          call spbsv(uplo, n, kd, nrhs, ab_plus, ldab, b_plus, ldb, info_fd)
          if (info_fd /= 0) then
            write (*, *) 'SKIP: perturbed + solve failed, info = ', info_fd
            stop 0
          end if

          ab_minus = ab_orig - h * dab_orig(idir, :, :)
          b_minus = b_orig - h * bd_orig(idir, :, :)
          call spbsv(uplo, n, kd, nrhs, ab_minus, ldab, b_minus, ldb, info_fd)
          if (info_fd /= 0) then
            write (*, *) 'SKIP: perturbed - solve failed, info = ', info_fd
            stop 0
          end if

          central_diff = (b_plus(i, ir) - b_minus(i, ir)) / (2.0e0 * h)
          if (abs(bd(idir, i, ir)) > 1.0e-10) then
            rel_err = abs(central_diff - bd(idir, i, ir)) / abs(bd(idir, i, ir))
          else
            rel_err = abs(central_diff - bd(idir, i, ir))
          end if
          max_err = max(max_err, rel_err)
          if (rel_err > 2.0e-1) then
            write (*, *) 'FAIL: idir,i,ir,rel_err = ', idir, i, ir, rel_err
            stop 1
          end if
        end do
      end do
    end do

    write (*, '(1x,a,es12.4)') 'Max relative error (dX): ', max_err
  end do  ! uplo loop

  write (*, '(1x,a)') 'All tests completed successfully.'
end program test_spbsv_dv
