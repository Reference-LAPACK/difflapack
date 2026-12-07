! Test CPPSVX_D vs central FD (FACT='N', packed HPD, UPLO='L').
program test_cppsvx_d
  use lapack_linear_test_helpers, only: lapack_strict_check_cppsvx
  implicit none

  integer, parameter :: n = 5, nrhs = 2, ldb = n, ldx = n
  integer, parameter :: npack = n * (n + 1) / 2
  real, parameter :: h = 1.0e-3
  character(len=1), parameter :: fact = 'N'
  character(len=1) :: uplo
  character(len=1) :: uplo_values(2)
  integer :: uplo_idx

  integer, parameter :: strict_mat_max_try = 128
  integer :: strict_try
  logical :: strict_ok

  integer :: info, info_fd, i, j, kk
  integer :: iseed(4)
  real :: rr(1), ri(1)
  complex :: ap(npack), afp(npack), b(ldb, nrhs), x(ldx, nrhs)
  complex :: dap(npack), bd(ldb, nrhs)
  complex :: ap_orig(npack), dap_orig(npack), b_orig(ldb, nrhs), bd_orig(ldb, nrhs)
  real :: s(n), rwork(n), ferr(nrhs), berr(nrhs), rcond
  complex :: work(3 * n)
  character(len=1) :: equed
  complex :: ap_plus(npack), ap_minus(npack), b_plus(ldb, nrhs), b_minus(ldb, nrhs)
  complex :: afp_w(npack), x_plus(ldx, nrhs), x_minus(ldx, nrhs)
  real :: max_err, rel_err
  complex :: central_diff

  external :: cppsvx, cppsvx_d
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
      iseed = (/1980, MOD(271+(42 + strict_try - 1)*7, 4096), MOD(3715+(42 + strict_try - 1)*13, 4096), 2*MOD(919+(42 + strict_try - 1)*19, 2048)+1/)

      kk = 0
      do j = 1, n
        do i = j, n
          kk = kk + 1
          if (i == j) then
            call slarnv(1, iseed, 1, rr)
            ap_orig(kk) = cmplx(5.0e0 * real(n) + rr(1) * 0.1e0, 0.0e0, 4)
          else
            call slarnv(1, iseed, 1, rr); call slarnv(1, iseed, 1, ri)
            ap_orig(kk) = cmplx((rr(1) * 2.0e0 - 1.0e0) * 0.25e0, (ri(1) * 2.0e0 - 1.0e0) * 0.25e0, 4)
          end if
        end do
      end do

      kk = 0
      do j = 1, n
        do i = j, n
          kk = kk + 1
          call slarnv(1, iseed, 1, rr); call slarnv(1, iseed, 1, ri)
          if (i == j) then
            dap_orig(kk) = cmplx((rr(1) * 2.0e0 - 1.0e0) * 0.08e0, 0.0e0, 4)
          else
            dap_orig(kk) = cmplx((rr(1) * 2.0e0 - 1.0e0) * 0.08e0, (ri(1) * 2.0e0 - 1.0e0) * 0.08e0, 4)
          end if
        end do
      end do

      do j = 1, nrhs
        do i = 1, n
          call slarnv(1, iseed, 1, rr); call slarnv(1, iseed, 1, ri)
          b_orig(i, j) = cmplx(rr(1) * 2.0e0 - 1.0e0, ri(1) * 2.0e0 - 1.0e0, 4)
        end do
      end do

      do j = 1, nrhs
        do i = 1, n
          call slarnv(1, iseed, 1, rr); call slarnv(1, iseed, 1, ri)
          bd_orig(i, j) = cmplx(rr(1) * 2.0e0 - 1.0e0, ri(1) * 2.0e0 - 1.0e0, 4)
        end do
      end do

      strict_ok = lapack_strict_check_cppsvx(uplo, n, ap_orig)
      if (strict_ok) exit
    end do
    if (.not. strict_ok) stop 1

    ap = ap_orig
    afp = (0.0e0, 0.0e0)
    b = b_orig
    equed = 'N'
    call cppsvx(fact, uplo, n, nrhs, ap, afp, equed, s, b, ldb, x, ldx, rcond, ferr, berr, work, rwork, info)
    if (info /= 0) stop 1

    dap = dap_orig
    bd = bd_orig
    call cppsvx_d(uplo, n, nrhs, dap, afp, x, ldx, bd, ldb, info)
    if (info /= 0) stop 1

    max_err = 0.0e0
    do j = 1, nrhs
      do i = 1, n
        ap_plus = ap_orig + h * dap_orig
        b_plus = b_orig + h * bd_orig
        afp_w = (0.0e0, 0.0e0)
        equed = 'N'
        call cppsvx(fact, uplo, n, nrhs, ap_plus, afp_w, equed, s, b_plus, ldb, x_plus, ldx, rcond, ferr, berr, work, rwork, &
            info_fd)
        if (info_fd /= 0) stop 0
        ap_minus = ap_orig - h * dap_orig
        b_minus = b_orig - h * bd_orig
        afp_w = (0.0e0, 0.0e0)
        equed = 'N'
        call cppsvx(fact, uplo, n, nrhs, ap_minus, afp_w, equed, s, b_minus, ldb, x_minus, ldx, rcond, ferr, berr, work, rwork, &
            info_fd)
        if (info_fd /= 0) stop 0
        central_diff = (x_plus(i, j) - x_minus(i, j)) / (2.0e0 * h)
        if (abs(bd(i, j)) > 1.0e-6) then
          rel_err = abs(central_diff - bd(i, j)) / abs(bd(i, j))
        else
          rel_err = abs(central_diff - bd(i, j))
        end if
        max_err = max(max_err, rel_err)
        if (rel_err > 2.0e-1) stop 1
      end do
    end do
  end do  ! uplo loop


  write (*, '(1x,a,es12.4)') 'Max rel err: ', max_err

end program test_cppsvx_d
