! Test SGBSV_D vs central FD (reference primal SGBSV).
program test_sgbsv_d
  use lapack_linear_test_helpers, only: lapack_strict_check_sgbsv
  implicit none

  integer, parameter :: n = 8, kl = 2, ku = 1, nrhs = 2
  integer, parameter :: ldab = 2 * kl + ku + 1
  integer, parameter :: ldb = n
  real, parameter :: h = 1.0e-4

  integer, parameter :: strict_mat_max_try = 128
  integer :: strict_try
  logical :: strict_ok

  integer :: info, info_fd, i, j, ir, ilo, ihi, kd
  integer :: ipiv(n), iseed(4)
  real :: rval(1)
  real :: ab(ldab, n), dab(ldab, n)
  real :: ab_orig(ldab, n), dab_orig(ldab, n)
  real :: b(ldb, nrhs), bd(ldb, nrhs)
  real :: b_orig(ldb, nrhs), bd_orig(ldb, nrhs)
  real :: ab_plus(ldab, n), ab_minus(ldab, n)
  real :: b_plus(ldb, nrhs), b_minus(ldb, nrhs)
  real :: x_plus(ldb, nrhs), x_minus(ldb, nrhs)
  real :: max_err, rel_err, central_diff

  external :: sgbsv, sgbsv_d
  interface
    subroutine slarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      real, intent(out) :: x(*)
    end subroutine
  end interface

  write (*, '(1x,a)') '========================================'
  write (*, '(1x,a)') 'Testing SGBSV_D (forward implicit solve)'
  write (*, '(1x,a)') '========================================'

  strict_ok = .false.
  do strict_try = 1, strict_mat_max_try
    iseed = (/2540, MOD(1585+(42 + strict_try - 1)*7, 4096), MOD(1938+(42 + strict_try - 1)*13, 4096), 2*MOD(246+(42 + strict_try - 1)*19, 2048)+1/)

    ab_orig = 0.0e0
    do j = 1, n
      ilo = max(1, j - ku)
      ihi = min(n, j + kl)
      do i = ilo, ihi
        if (i /= j) then
          call slarnv(1, iseed, 1, rval)
          kd = kl + ku + 1 + i - j
          ab_orig(kd, j) = (rval(1) * 2.0e0 - 1.0e0) * 0.15e0
        end if
      end do
      kd = kl + ku + 1
      ab_orig(kd, j) = ab_orig(kd, j) + 4.0e0 * real(n)
    end do

    dab_orig = 0.0e0
    do j = 1, n
      ilo = max(1, j - ku)
      ihi = min(n, j + kl)
      do i = ilo, ihi
        call slarnv(1, iseed, 1, rval)
        kd = kl + ku + 1 + i - j
        dab_orig(kd, j) = (rval(1) * 2.0e0 - 1.0e0) * 0.05e0
      end do
    end do

    do ir = 1, nrhs
      do i = 1, n
        call slarnv(1, iseed, 1, rval)
        b_orig(i, ir) = rval(1) * 2.0e0 - 1.0e0
      end do
    end do

    do ir = 1, nrhs
      do i = 1, n
        call slarnv(1, iseed, 1, rval)
        bd_orig(i, ir) = rval(1) * 2.0e0 - 1.0e0
      end do
    end do

    strict_ok = lapack_strict_check_sgbsv(n, kl, ku, ab_orig, ldab)
    if (strict_ok) exit
  end do
  if (.not. strict_ok) then
    write (*, *) 'FAIL: strict matrix check (SGBSV) exhausted tries'
    stop 1
  end if

  ab = ab_orig
  b = b_orig
  dab = dab_orig
  bd = bd_orig
  call sgbsv_d(n, kl, ku, nrhs, ab, dab, ldab, ipiv, b, bd, ldb, info)
  if (info /= 0) then
    write (*, *) 'ERROR: SGBSV_D returned info = ', info
    stop 1
  end if

  max_err = 0.0e0
  do ir = 1, nrhs
    do i = 1, n
      ab_plus = ab_orig + h * dab_orig
      b_plus = b_orig + h * bd_orig
      call sgbsv(n, kl, ku, nrhs, ab_plus, ldab, ipiv, b_plus, ldb, info_fd)
      if (info_fd /= 0) then
        write (*, *) 'SKIP: perturbed + solve failed, info = ', info_fd
        stop 0
      end if

      ab_minus = ab_orig - h * dab_orig
      b_minus = b_orig - h * bd_orig
      call sgbsv(n, kl, ku, nrhs, ab_minus, ldab, ipiv, b_minus, ldb, info_fd)
      if (info_fd /= 0) then
        write (*, *) 'SKIP: perturbed - solve failed, info = ', info_fd
        stop 0
      end if

      x_plus = b_plus
      x_minus = b_minus
      central_diff = (x_plus(i, ir) - x_minus(i, ir)) / (2.0e0 * h)
      if (abs(bd(i, ir)) > 1.0e-10) then
        rel_err = abs(central_diff - bd(i, ir)) / abs(bd(i, ir))
      else
        rel_err = abs(central_diff - bd(i, ir))
      end if
      max_err = max(max_err, rel_err)
      if (rel_err > 2.0e-1) then
        write (*, *) 'FAIL: large rel error at (i,ir)=', i, ir, ' rel_err=', rel_err
        stop 1
      end if
    end do
  end do

  write (*, '(1x,a,es12.4)') 'Max relative error (dX): ', max_err
  write (*, '(1x,a)') 'All tests completed successfully.'
end program test_sgbsv_d
