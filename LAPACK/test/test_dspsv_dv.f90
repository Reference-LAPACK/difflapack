! Vector forward test for DSPSV_DV vs central FD.
program test_dspsv_dv
  use lapack_linear_test_helpers, only: lapack_strict_check_dspsv
  implicit none

  integer, parameter :: n = 5, nrhs = 2, ldb = n, ndir = 2
  integer, parameter :: npack = n*(n + 1)/2
  double precision, parameter :: h = 1.0d-6

  character(len=1) :: uplo
  character(len=1) :: uplo_values(2)
  integer :: uplo_idx
  double precision :: ap_temp(n*(n+1)/2)
  double precision :: dap_temp(ndir, n*(n+1)/2)

  integer, parameter :: strict_mat_max_try = 128
  integer :: strict_try
  logical :: strict_ok

  integer :: info, info_fd, i, j, kk, idir
  integer :: ipiv(n), iseed(4)
  double precision :: rval(1)

  double precision :: ap(npack), b(ldb, nrhs)
  double precision :: ap_orig(npack), b_orig(ldb, nrhs)
  double precision :: dap(ndir, npack), dap_orig(ndir, npack)
  double precision :: bd(ndir, ldb, nrhs), bd_orig(ndir, ldb, nrhs)
  double precision :: ap_plus(npack), ap_minus(npack)
  double precision :: b_plus(ldb, nrhs), b_minus(ldb, nrhs)
  double precision :: central_diff, rel_err, max_err

  external :: dspsv, dspsv_dv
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
    write (*, '(1x,a)') 'Testing DSPSV_DV (vector forward)'
    write (*, '(1x,a)') '========================================'

    strict_ok = .false.
    do strict_try = 1, strict_mat_max_try
      iseed = (/2455, MOD(1803+(42 + strict_try - 1)*7, 4096), MOD(1366+(42 + strict_try - 1)*13, 4096), 2*MOD(1375+(42 + strict_try - 1)*19, 2048)+1/)

      kk = 0
      do j = 1, n
        do i = j, n
          kk = kk + 1
          if (i == j) then
            if (mod(j, 2) == 0) then
              ap_orig(kk) = -2.5d0*dble(n)
            else
              ap_orig(kk) = 2.5d0*dble(n)
            end if
          else
            call dlarnv(1, iseed, 1, rval)
            ap_orig(kk) = (rval(1)*2.0d0 - 1.0d0)*0.25d0
          end if
        end do
      end do

      do idir = 1, ndir
        kk = 0
        do j = 1, n
          do i = j, n
            kk = kk + 1
            call dlarnv(1, iseed, 1, rval)
            dap_orig(idir, kk) = (rval(1)*2.0d0 - 1.0d0)*0.08d0
          end do
        end do
        do j = 1, nrhs
          do i = 1, n
            call dlarnv(1, iseed, 1, rval)
            bd_orig(idir, i, j) = rval(1)*2.0d0 - 1.0d0
          end do
        end do
      end do

      do j = 1, nrhs
        do i = 1, n
          call dlarnv(1, iseed, 1, rval)
          b_orig(i, j) = rval(1)*2.0d0 - 1.0d0
        end do
      end do

    ! Convert packed storage from L to U format if needed
    if (uplo == 'U') then
      ap_temp = ap_orig
      ap_orig = 0.0d0
      do j = 1, n
        do i = 1, j
          ap_orig(i + j*(j-1)/2) = ap_temp(j + (2*n-i)*(i-1)/2)
        end do
      end do
      dap_temp = dap_orig
      dap_orig = 0.0d0
      do idir = 1, ndir
        do j = 1, n
          do i = 1, j
            dap_orig(idir, i + j*(j-1)/2) = dap_temp(idir, j + (2*n-i)*(i-1)/2)
          end do
        end do
      end do
    end if

      strict_ok = lapack_strict_check_dspsv(uplo, n, ap_orig)
      if (strict_ok) exit
    end do
    if (.not. strict_ok) then
      write (*, *) 'FAIL: strict matrix check (DSPSV) exhausted tries'
      stop 1
    end if

    ap = ap_orig
    b = b_orig
    dap = dap_orig
    bd = bd_orig
    call dspsv_dv(uplo, n, npack, nrhs, ap, dap, ipiv, b, bd, ldb, info, ndir)
    if (info /= 0) then
      write (*, *) 'ERROR: DSPSV_DV returned info = ', info
      stop 1
    end if

    max_err = 0.0d0
    do idir = 1, ndir
      do j = 1, nrhs
        do i = 1, n
          ap_plus = ap_orig + h*dap_orig(idir, :)
          b_plus = b_orig + h*bd_orig(idir, :, :)
          call dspsv(uplo, n, nrhs, ap_plus, ipiv, b_plus, ldb, info_fd)
          if (info_fd /= 0) then
            write (*, *) 'SKIP: perturbed + solve failed, info = ', info_fd
            stop 0
          end if

          ap_minus = ap_orig - h*dap_orig(idir, :)
          b_minus = b_orig - h*bd_orig(idir, :, :)
          call dspsv(uplo, n, nrhs, ap_minus, ipiv, b_minus, ldb, info_fd)
          if (info_fd /= 0) then
            write (*, *) 'SKIP: perturbed - solve failed, info = ', info_fd
            stop 0
          end if

          central_diff = (b_plus(i, j) - b_minus(i, j))/(2.0d0*h)
          if (abs(bd(idir, i, j)) > 1.0d-10) then
            rel_err = abs(central_diff - bd(idir, i, j))/abs(bd(idir, i, j))
          else
            rel_err = abs(central_diff - bd(idir, i, j))
          end if
          max_err = max(max_err, rel_err)
          if (rel_err > 5.0d-3) then
            write (*, *) 'FAIL: large rel error idir (i,j)=', idir, i, j, rel_err
            stop 1
          end if
        end do
      end do
    end do

    write (*, '(1x,a,es12.4)') 'Max relative error (dX): ', max_err
  end do  ! uplo loop

  write (*, '(1x,a)') 'All tests completed successfully.'
end program test_dspsv_dv
