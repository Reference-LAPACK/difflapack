! Vector forward test for DGBSV_DV vs central FD.
program test_dgbsv_dv
  use lapack_linear_test_helpers, only: lapack_strict_check_dgbsv
  implicit none

  integer, parameter :: n = 8, kl = 2, ku = 1, nrhs = 2, ndir = 2
  integer, parameter :: ldab = 2 * kl + ku + 1
  integer, parameter :: ldb = n
  double precision, parameter :: h = 1.0d-6

  integer, parameter :: strict_mat_max_try = 128
  integer :: strict_try
  logical :: strict_ok

  integer :: info, info_fd, i, j, ir, idir, ilo, ihi, kd
  integer :: ipiv(n), iseed(4)
  double precision :: rval(1)

  double precision :: ab(ldab, n), b(ldb, nrhs)
  double precision :: ab_orig(ldab, n), b_orig(ldb, nrhs)
  double precision :: dab(ndir, ldab, n), dab_orig(ndir, ldab, n)
  double precision :: bd(ndir, ldb, nrhs), bd_orig(ndir, ldb, nrhs)
  double precision :: ab_plus(ldab, n), ab_minus(ldab, n)
  double precision :: b_plus(ldb, nrhs), b_minus(ldb, nrhs)
  double precision :: central_diff, rel_err, max_err

  external :: dgbsv, dgbsv_dv
  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
    end subroutine
  end interface

  write (*, '(1x,a)') '========================================'
  write (*, '(1x,a)') 'Testing DGBSV_DV (vector forward)'
  write (*, '(1x,a)') '========================================'

  strict_ok = .false.
  do strict_try = 1, strict_mat_max_try
    iseed = (/1237, MOD(587+(42 + strict_try - 1)*7, 4096), MOD(2275+(42 + strict_try - 1)*13, 4096), 2*MOD(249+(42 + strict_try - 1)*19, 2048)+1/)

    ab_orig = 0.0d0
    do j = 1, n
      ilo = max(1, j - ku)
      ihi = min(n, j + kl)
      do i = ilo, ihi
        if (i /= j) then
          call dlarnv(1, iseed, 1, rval)
          kd = kl + ku + 1 + i - j
          ab_orig(kd, j) = (rval(1) * 2.0d0 - 1.0d0) * 0.15d0
        end if
      end do
      kd = kl + ku + 1
      ab_orig(kd, j) = ab_orig(kd, j) + 4.0d0 * dble(n)
    end do

    dab_orig = 0.0d0
    do idir = 1, ndir
      do j = 1, n
        ilo = max(1, j - ku)
        ihi = min(n, j + kl)
        do i = ilo, ihi
          call dlarnv(1, iseed, 1, rval)
          kd = kl + ku + 1 + i - j
          dab_orig(idir, kd, j) = (rval(1) * 2.0d0 - 1.0d0) * 0.05d0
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

    strict_ok = lapack_strict_check_dgbsv(n, kl, ku, ab_orig, ldab)
    if (strict_ok) exit
  end do
  if (.not. strict_ok) then
    write (*, *) 'FAIL: strict matrix check (DGBSV) exhausted tries'
    stop 1
  end if

  ab = ab_orig
  b = b_orig
  dab = dab_orig
  bd = bd_orig
  call dgbsv_dv(n, kl, ku, nrhs, ab, dab, ldab, ipiv, b, bd, ldb, info, ndir)
  if (info /= 0) then
    write (*, *) 'ERROR: DGBSV_DV returned info = ', info
    stop 1
  end if

  max_err = 0.0d0
  do idir = 1, ndir
    do ir = 1, nrhs
      do i = 1, n
        ab_plus = ab_orig + h * dab_orig(idir, :, :)
        b_plus = b_orig + h * bd_orig(idir, :, :)
        call dgbsv(n, kl, ku, nrhs, ab_plus, ldab, ipiv, b_plus, ldb, info_fd)
        if (info_fd /= 0) then
          write (*, *) 'SKIP: perturbed + solve failed, info = ', info_fd
          stop 0
        end if

        ab_minus = ab_orig - h * dab_orig(idir, :, :)
        b_minus = b_orig - h * bd_orig(idir, :, :)
        call dgbsv(n, kl, ku, nrhs, ab_minus, ldab, ipiv, b_minus, ldb, info_fd)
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
  write (*, '(1x,a)') 'All tests completed successfully.'
end program test_dgbsv_dv
