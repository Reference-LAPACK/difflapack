! Test DSPSVX_D vs central FD (FACT='N', packed symmetric indefinite, UPLO='L').
program test_dspsvx_d
  use lapack_linear_test_helpers, only: lapack_strict_check_dspsvx
  implicit none

  integer, parameter :: n = 5, nrhs = 2, ldb = n, ldx = n
  integer, parameter :: npack = n * (n + 1) / 2
  double precision, parameter :: h = 1.0d-6
  character(len=1), parameter :: fact = 'N'
  character(len=1) :: uplo
  character(len=1) :: uplo_values(2)
  integer :: uplo_idx
  double precision :: ap_temp(n*(n+1)/2)
  double precision :: dap_temp(n*(n+1)/2)

  integer, parameter :: strict_mat_max_try = 128
  integer :: strict_try
  logical :: strict_ok

  integer :: info, info_fd, i, j, kk
  integer :: ipiv(n), iwork(n), iseed(4)
  double precision :: rval(1)
  double precision :: ap(npack), afp(npack), b(ldb, nrhs), x(ldx, nrhs)
  double precision :: dap(npack), bd(ldb, nrhs)
  double precision :: ap_orig(npack), dap_orig(npack), b_orig(ldb, nrhs), bd_orig(ldb, nrhs)
  double precision :: work(3 * n), ferr(nrhs), berr(nrhs), rcond
  double precision :: ap_plus(npack), ap_minus(npack), b_plus(ldb, nrhs), b_minus(ldb, nrhs)
  double precision :: afp_w(npack), x_plus(ldx, nrhs), x_minus(ldx, nrhs)
  double precision :: max_err, rel_err, central_diff

  external :: dspsvx, dspsvx_d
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
    write (*, '(1x,a)') 'Testing DSPSVX_D (forward)'
    write (*, '(1x,a)') '========================================'

    strict_ok = .false.
    do strict_try = 1, strict_mat_max_try
      iseed = (/2792, MOD(205+(42 + strict_try - 1)*7, 4096), MOD(3851+(42 + strict_try - 1)*13, 4096), 2*MOD(790+(42 + strict_try - 1)*19, 2048)+1/)

      kk = 0
      do j = 1, n
        do i = j, n
          kk = kk + 1
          if (i == j) then
            if (mod(j, 2) == 0) then
              ap_orig(kk) = -2.5d0 * dble(n)
            else
              ap_orig(kk) = 2.5d0 * dble(n)
            end if
          else
            call dlarnv(1, iseed, 1, rval)
            ap_orig(kk) = (rval(1) * 2.0d0 - 1.0d0) * 0.25d0
          end if
        end do
      end do

      kk = 0
      do j = 1, n
        do i = j, n
          kk = kk + 1
          call dlarnv(1, iseed, 1, rval)
          dap_orig(kk) = (rval(1) * 2.0d0 - 1.0d0) * 0.08d0
        end do
      end do

      do j = 1, nrhs
        do i = 1, n
          call dlarnv(1, iseed, 1, rval)
          b_orig(i, j) = rval(1) * 2.0d0 - 1.0d0
        end do
      end do

      do j = 1, nrhs
        do i = 1, n
          call dlarnv(1, iseed, 1, rval)
          bd_orig(i, j) = rval(1) * 2.0d0 - 1.0d0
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
      do j = 1, n
        do i = 1, j
          dap_orig(i + j*(j-1)/2) = dap_temp(j + (2*n-i)*(i-1)/2)
        end do
      end do
    end if

      strict_ok = lapack_strict_check_dspsvx(uplo, n, ap_orig)
      if (strict_ok) exit
    end do
    if (.not. strict_ok) then
      write (*, *) 'FAIL: strict matrix check (DSPSVX) exhausted tries'
      stop 1
    end if

    ap = ap_orig
    afp = 0.0d0
    b = b_orig
    call dspsvx(fact, uplo, n, nrhs, ap, afp, ipiv, b, ldb, x, ldx, rcond, ferr, berr, work, iwork, info)
    if (info /= 0) then
      write (*, *) 'ERROR: DSPSVX returned info = ', info
      stop 1
    end if

    dap = dap_orig
    bd = bd_orig
    call dspsvx_d(uplo, n, nrhs, dap, afp, ipiv, x, ldx, bd, ldb, info)
    if (info /= 0) then
      write (*, *) 'ERROR: DSPSVX_D returned info = ', info
      stop 1
    end if

    max_err = 0.0d0
    do j = 1, nrhs
      do i = 1, n
        ap_plus = ap_orig + h * dap_orig
        b_plus = b_orig + h * bd_orig
        afp_w = 0.0d0
        call dspsvx(fact, uplo, n, nrhs, ap_plus, afp_w, ipiv, b_plus, ldb, x_plus, ldx, rcond, ferr, berr, work, iwork, info_fd)
        if (info_fd /= 0) then
          write (*, *) 'SKIP: DSPSVX (+h) info = ', info_fd
          stop 0
        end if

        ap_minus = ap_orig - h * dap_orig
        b_minus = b_orig - h * bd_orig
        afp_w = 0.0d0
        call dspsvx(fact, uplo, n, nrhs, ap_minus, afp_w, ipiv, b_minus, ldb, x_minus, ldx, rcond, ferr, berr, work, iwork, &
            info_fd)
        if (info_fd /= 0) then
          write (*, *) 'SKIP: DSPSVX (-h) info = ', info_fd
          stop 0
        end if

        central_diff = (x_plus(i, j) - x_minus(i, j)) / (2.0d0 * h)
        if (abs(bd(i, j)) > 1.0d-10) then
          rel_err = abs(central_diff - bd(i, j)) / abs(bd(i, j))
        else
          rel_err = abs(central_diff - bd(i, j))
        end if
        max_err = max(max_err, rel_err)
        if (rel_err > 5.0d-3) then
          write (*, *) 'FAIL: rel_err at (i,j)=', i, j, rel_err
          stop 1
        end if
      end do
    end do

    write (*, '(1x,a,es12.4)') 'Max relative error (dX): ', max_err
  end do  ! uplo loop

  write (*, '(1x,a)') 'All tests completed successfully.'
end program test_dspsvx_d
