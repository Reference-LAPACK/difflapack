! Test SPPSVX_D vs central FD (FACT='N', packed SPD, UPLO='L').
program test_sppsvx_d
  use lapack_linear_test_helpers, only: lapack_strict_check_sppsvx
  implicit none

  integer, parameter :: n = 5, nrhs = 2, ldb = n, ldx = n
  integer, parameter :: npack = n * (n + 1) / 2
  real, parameter :: h = 1.0e-3
  character(len=1), parameter :: fact = 'N'
  character(len=1) :: uplo
  character(len=1) :: uplo_values(2)
  integer :: uplo_idx
  real :: ap_temp(n*(n+1)/2)
  real :: dap_temp(n*(n+1)/2)

  integer, parameter :: strict_mat_max_try = 128
  integer :: strict_try
  logical :: strict_ok

  integer :: info, info_fd, i, j, kk
  integer :: iwork(n), iseed(4)
  real :: rval(1)
  real :: ap(npack), afp(npack), b(ldb, nrhs), x(ldx, nrhs)
  real :: dap(npack), bd(ldb, nrhs)
  real :: ap_orig(npack), dap_orig(npack), b_orig(ldb, nrhs), bd_orig(ldb, nrhs)
  real :: s(n), work(3 * n), ferr(nrhs), berr(nrhs), rcond
  character(len=1) :: equed
  real :: ap_plus(npack), ap_minus(npack), b_plus(ldb, nrhs), b_minus(ldb, nrhs)
  real :: afp_w(npack), x_plus(ldx, nrhs), x_minus(ldx, nrhs)
  real :: max_err, rel_err, central_diff

  external :: sppsvx, sppsvx_d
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
    write (*, '(1x,a)') 'Testing SPPSVX_D (forward)'
    write (*, '(1x,a)') '========================================'

    strict_ok = .false.
    do strict_try = 1, strict_mat_max_try
      iseed = (/2049, MOD(3549+(42 + strict_try - 1)*7, 4096), MOD(1252+(42 + strict_try - 1)*13, 4096), 2*MOD(787+(42 + strict_try - 1)*19, 2048)+1/)

      kk = 0
      do j = 1, n
        do i = j, n
          kk = kk + 1
          if (i == j) then
            ap_orig(kk) = 5.0e0 * real(n)
          else
            call slarnv(1, iseed, 1, rval)
            ap_orig(kk) = (rval(1) * 2.0e0 - 1.0e0) * 0.25e0
          end if
        end do
      end do

      kk = 0
      do j = 1, n
        do i = j, n
          kk = kk + 1
          call slarnv(1, iseed, 1, rval)
          dap_orig(kk) = (rval(1) * 2.0e0 - 1.0e0) * 0.08e0
        end do
      end do

      do j = 1, nrhs
        do i = 1, n
          call slarnv(1, iseed, 1, rval)
          b_orig(i, j) = rval(1) * 2.0e0 - 1.0e0
        end do
      end do

      do j = 1, nrhs
        do i = 1, n
          call slarnv(1, iseed, 1, rval)
          bd_orig(i, j) = rval(1) * 2.0e0 - 1.0e0
        end do
      end do

    ! Convert packed storage from L to U format if needed
    if (uplo == 'U') then
      ap_temp = ap_orig
      ap_orig = 0.0e0
      do j = 1, n
        do i = 1, j
          ap_orig(i + j*(j-1)/2) = ap_temp(j + (2*n-i)*(i-1)/2)
        end do
      end do
      dap_temp = dap_orig
      dap_orig = 0.0e0
      do j = 1, n
        do i = 1, j
          dap_orig(i + j*(j-1)/2) = dap_temp(j + (2*n-i)*(i-1)/2)
        end do
      end do
    end if

      strict_ok = lapack_strict_check_sppsvx(uplo, n, ap_orig)
      if (strict_ok) exit
    end do
    if (.not. strict_ok) then
      write (*, *) 'FAIL: strict matrix check (SPPSVX) exhausted tries'
      stop 1
    end if

    ap = ap_orig
    afp = 0.0e0
    b = b_orig
    equed = 'N'
    call sppsvx(fact, uplo, n, nrhs, ap, afp, equed, s, b, ldb, x, ldx, rcond, ferr, berr, work, iwork, info)
    if (info /= 0) then
      write (*, *) 'ERROR: SPPSVX returned info = ', info
      stop 1
    end if

    dap = dap_orig
    bd = bd_orig
    call sppsvx_d(uplo, n, nrhs, dap, afp, x, ldx, bd, ldb, info)
    if (info /= 0) then
      write (*, *) 'ERROR: SPPSVX_D returned info = ', info
      stop 1
    end if

    max_err = 0.0e0
    do j = 1, nrhs
      do i = 1, n
        ap_plus = ap_orig + h * dap_orig
        b_plus = b_orig + h * bd_orig
        afp_w = 0.0e0
        equed = 'N'
        call sppsvx(fact, uplo, n, nrhs, ap_plus, afp_w, equed, s, b_plus, ldb, x_plus, ldx, rcond, ferr, berr, work, iwork, &
            info_fd)
        if (info_fd /= 0) then
          write (*, *) 'SKIP: SPPSVX (+h) info = ', info_fd
          stop 0
        end if

        ap_minus = ap_orig - h * dap_orig
        b_minus = b_orig - h * bd_orig
        afp_w = 0.0e0
        equed = 'N'
        call sppsvx(fact, uplo, n, nrhs, ap_minus, afp_w, equed, s, b_minus, ldb, x_minus, ldx, rcond, ferr, berr, work, &
            iwork, info_fd)
        if (info_fd /= 0) then
          write (*, *) 'SKIP: SPPSVX (-h) info = ', info_fd
          stop 0
        end if

        central_diff = (x_plus(i, j) - x_minus(i, j)) / (2.0e0 * h)
        if (abs(bd(i, j)) > 1.0e-10) then
          rel_err = abs(central_diff - bd(i, j)) / abs(bd(i, j))
        else
          rel_err = abs(central_diff - bd(i, j))
        end if
        max_err = max(max_err, rel_err)
        if (rel_err > 5.0e-2) then
          write (*, *) 'FAIL: rel_err at (i,j)=', i, j, rel_err
          stop 1
        end if
      end do
    end do

    write (*, '(1x,a,es12.4)') 'Max relative error (dX): ', max_err
  end do  ! uplo loop

  write (*, '(1x,a)') 'All tests completed successfully.'
end program test_sppsvx_d
