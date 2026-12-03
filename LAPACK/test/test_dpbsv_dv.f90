! Vector forward test for DPBSV_DV vs central FD.
program test_dpbsv_dv
  use lapack_linear_test_helpers, only: lapack_strict_check_dpbsv
  implicit none

  integer, parameter :: n = 10, kd = 2, nrhs = 2, ndir = 2
  integer, parameter :: ldab = kd + 1
  integer, parameter :: ldb = n
  double precision, parameter :: h = 1.0d-6

  character(len=1) :: uplo
  character(len=1) :: uplo_values(2)
  integer :: uplo_idx
  double precision :: ab_temp(ldab, n)
  double precision :: dab_temp(ndir, ldab, n)

  integer, parameter :: strict_mat_max_try = 128
  integer :: strict_try
  logical :: strict_ok

  integer :: info, info_fd, i, ir, idir, jj, ii, kr
  integer :: iseed(4)
  double precision :: rval(1)

  double precision :: ab(ldab, n), b(ldb, nrhs)
  double precision :: ab_orig(ldab, n), b_orig(ldb, nrhs)
  double precision :: dab(ndir, ldab, n), dab_orig(ndir, ldab, n)
  double precision :: bd(ndir, ldb, nrhs), bd_orig(ndir, ldb, nrhs)
  double precision :: ab_plus(ldab, n), ab_minus(ldab, n)
  double precision :: b_plus(ldb, nrhs), b_minus(ldb, nrhs)
  double precision :: central_diff, rel_err, max_err

  external :: dpbsv, dpbsv_dv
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
    write (*, '(1x,a)') 'Testing DPBSV_DV (vector forward)'
    write (*, '(1x,a)') '========================================'

    strict_ok = .false.
    do strict_try = 1, strict_mat_max_try
      iseed = (/1536, MOD(2994+(42 + strict_try - 1)*7, 4096), MOD(3977+(42 + strict_try - 1)*13, 4096), 2*MOD(14+(42 + strict_try - 1)*19, 2048)+1/)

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
      do idir = 1, ndir
        do jj = 1, n
          do ii = jj, min(n, jj + kd)
            call dlarnv(1, iseed, 1, rval)
            kr = 1 + ii - jj
            dab_orig(idir, kr, jj) = (rval(1) * 2.0d0 - 1.0d0) * 0.06d0
          end do
        end do
        do ir = 1, nrhs
          do i = 1, n
            call dlarnv(1, iseed, 1, rval)
            bd_orig(idir, i, ir) = rval(1) * 2.0d0 - 1.0d0
          end do
        end do
      end do

      do ir = 1, nrhs
        do i = 1, n
          call dlarnv(1, iseed, 1, rval)
          b_orig(i, ir) = rval(1) * 2.0d0 - 1.0d0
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
      do idir = 1, ndir
        do jj = 1, n
          do ii = max(1, jj - kd), jj
            dab_orig(idir, kd + 1 + ii - jj, jj) = dab_temp(idir, 1 + jj - ii, ii)
          end do
        end do
      end do
    end if

      strict_ok = lapack_strict_check_dpbsv(uplo, n, kd, ab_orig, ldab)
      if (strict_ok) exit
    end do
    if (.not. strict_ok) then
      write (*, *) 'FAIL: strict matrix check (DPBSV) exhausted tries'
      stop 1
    end if

    ab = ab_orig
    b = b_orig
    dab = dab_orig
    bd = bd_orig
    call dpbsv_dv(uplo, n, kd, nrhs, ab, dab, ldab, b, bd, ldb, info, ndir)
    if (info /= 0) then
      write (*, *) 'ERROR: DPBSV_DV returned info = ', info
      stop 1
    end if

    max_err = 0.0d0
    do idir = 1, ndir
      do ir = 1, nrhs
        do i = 1, n
          ab_plus = ab_orig + h * dab_orig(idir, :, :)
          b_plus = b_orig + h * bd_orig(idir, :, :)
          call dpbsv(uplo, n, kd, nrhs, ab_plus, ldab, b_plus, ldb, info_fd)
          if (info_fd /= 0) then
            write (*, *) 'SKIP: perturbed + solve failed, info = ', info_fd
            stop 0
          end if

          ab_minus = ab_orig - h * dab_orig(idir, :, :)
          b_minus = b_orig - h * bd_orig(idir, :, :)
          call dpbsv(uplo, n, kd, nrhs, ab_minus, ldab, b_minus, ldb, info_fd)
          if (info_fd /= 0) then
            write (*, *) 'SKIP: perturbed - solve failed, info = ', info_fd
            stop 0
          end if

          central_diff = (b_plus(i, ir) - b_minus(i, ir)) / (2.0d0 * h)
          if (abs(bd(idir, i, ir)) > 1.0d-10) then
            rel_err = abs(central_diff - bd(idir, i, ir)) / abs(bd(idir, i, ir))
          else
            rel_err = abs(central_diff - bd(idir, i, ir))
          end if
          max_err = max(max_err, rel_err)
          if (rel_err > 2.0d-2) then
            write (*, *) 'FAIL: idir,i,ir,rel_err = ', idir, i, ir, rel_err
            stop 1
          end if
        end do
      end do
    end do

    write (*, '(1x,a,es12.4)') 'Max relative error (dX): ', max_err
  end do  ! uplo loop

  write (*, '(1x,a)') 'All tests completed successfully.'
end program test_dpbsv_dv
