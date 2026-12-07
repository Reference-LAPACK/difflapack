! Reverse test for CSPSVX_B.
program test_cspsvx_b
  use lapack_linear_test_helpers, only: lapack_strict_check_cspsvx
  implicit none

  integer, parameter :: n = 5, nrhs = 2, ldb = n, ldx = n
  integer, parameter :: npack = n * (n + 1) / 2
  real, parameter :: h = 1.0e-3
  real, parameter :: fail_tol = 3.0e-2
  character(len=1), parameter :: fact = 'N'
  character(len=1) :: uplo
  character(len=1) :: uplo_values(2)
  integer :: uplo_idx
  complex :: ap_temp(n*(n+1)/2)

  integer, parameter :: strict_mat_max_try = 128
  integer :: strict_try, info, info_fd, i, j, kk
  integer :: ipiv(n), iseed(4)
  logical :: strict_ok
  real :: rr(1), ri(1), vjp_ad, vjp_fd, abs_error, abs_reference, relative_error
  complex :: ap(npack), afp(npack), b(ldb, nrhs), x(ldx, nrhs)
  complex :: adb(npack), bdb(ldb, nrhs)
  complex :: ap_orig(npack), b_orig(ldb, nrhs)
  complex :: ap_dir(npack), b_dir(ldb, nrhs)
  complex :: ap_p(npack), ap_m(npack), b_p(ldb, nrhs), b_m(ldb, nrhs)
  real :: rwork(3 * n), ferr(nrhs), berr(nrhs), rcond
  complex :: work(3 * n)
  complex :: afp_w(npack), x_fd(ldx, nrhs)
  complex :: x_bar(ldb, nrhs)

  external :: cspsvx, cspsvx_b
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
      iseed = (/2080, MOD(311+(42 + strict_try - 1)*7, 4096), MOD(536+(42 + strict_try - 1)*13, 4096), 2*MOD(1091+(42 + strict_try - 1)*19, 2048)+1/)
      kk = 0
      do j = 1, n
        do i = j, n
          kk = kk + 1
          if (i == j) then
            if (mod(j, 2) == 0) then
              ap_orig(kk) = cmplx(-2.5e0 * real(n), 0.0e0, 4)
            else
              ap_orig(kk) = cmplx(2.5e0 * real(n), 0.0e0, 4)
            end if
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
            ap_dir(kk) = cmplx((rr(1) * 2.0e0 - 1.0e0) * 0.08e0, 0.0e0, 4)
          else
            ap_dir(kk) = cmplx((rr(1) * 2.0e0 - 1.0e0) * 0.08e0, (ri(1) * 2.0e0 - 1.0e0) * 0.08e0, 4)
          end if
        end do
      end do
      ! Convert ap_dir from L to U format if needed
      if (uplo == 'U') then
        ap_temp = ap_dir
        ap_dir = (0.0e0,0.0e0)
        do j = 1, n
          do i = 1, j
            ap_dir(i + j*(j-1)/2) = ap_temp(j + (2*n-i)*(i-1)/2)
          end do
        end do
      end if
      do j = 1, nrhs
        do i = 1, n
          call slarnv(1, iseed, 1, rr); call slarnv(1, iseed, 1, ri)
          b_orig(i, j) = cmplx(rr(1) * 2.0e0 - 1.0e0, ri(1) * 2.0e0 - 1.0e0, 4)
        end do
      end do
      do j = 1, nrhs
        do i = 1, n
          call slarnv(1, iseed, 1, rr); call slarnv(1, iseed, 1, ri)
          b_dir(i, j) = cmplx(rr(1) * 2.0e0 - 1.0e0, ri(1) * 2.0e0 - 1.0e0, 4)
        end do
      end do
      do j = 1, nrhs
        do i = 1, n
          call slarnv(1, iseed, 1, rr); call slarnv(1, iseed, 1, ri)
          x_bar(i, j) = cmplx(rr(1) * 2.0e0 - 1.0e0, ri(1) * 2.0e0 - 1.0e0, 4)
        end do
      end do
    ! Convert packed storage from L to U format if needed
    if (uplo == 'U') then
      ap_temp = ap_orig
      ap_orig = (0.0e0,0.0e0)
      do j = 1, n
        do i = 1, j
          ap_orig(i + j*(j-1)/2) = ap_temp(j + (2*n-i)*(i-1)/2)
        end do
      end do
    end if

      strict_ok = lapack_strict_check_cspsvx(uplo, n, ap_orig)
      if (strict_ok) exit
    end do
    if (.not. strict_ok) stop 1

    ap = ap_orig
    afp = (0.0e0, 0.0e0)
    b = b_orig
    call cspsvx(fact, uplo, n, nrhs, ap, afp, ipiv, b, ldb, x, ldx, rcond, ferr, berr, work, rwork, info)
    if (info /= 0) stop 0

    bdb = x_bar
    call cspsvx_b(uplo, n, nrhs, afp, adb, ipiv, x, bdb, ldx, ldb, info)
    if (info /= 0) stop 0

    vjp_ad = 0.0e0
    do kk = 1, npack
      vjp_ad = vjp_ad + real(real(conjg(adb(kk)) * ap_dir(kk)))
    end do
    do j = 1, nrhs
      do i = 1, n
        vjp_ad = vjp_ad + real(real(conjg(bdb(i, j)) * b_dir(i, j)))
      end do
    end do

    ap_p = ap_orig + h * ap_dir
    b_p = b_orig + h * b_dir
    afp_w = (0.0e0, 0.0e0)
    call cspsvx(fact, uplo, n, nrhs, ap_p, afp_w, ipiv, b_p, ldb, x_fd, ldx, rcond, ferr, berr, work, rwork, info_fd)
    if (info_fd /= 0) stop 0
    vjp_fd = 0.0e0
    do j = 1, nrhs
      do i = 1, n
        vjp_fd = vjp_fd + real(real(conjg(x_fd(i, j)) * x_bar(i, j)))
      end do
    end do
    ap_m = ap_orig - h * ap_dir
    b_m = b_orig - h * b_dir
    afp_w = (0.0e0, 0.0e0)
    call cspsvx(fact, uplo, n, nrhs, ap_m, afp_w, ipiv, b_m, ldb, x_fd, ldx, rcond, ferr, berr, work, rwork, info_fd)
    if (info_fd /= 0) stop 0
    do j = 1, nrhs
      do i = 1, n
        vjp_fd = vjp_fd - real(real(conjg(x_fd(i, j)) * x_bar(i, j)))
      end do
    end do
    vjp_fd = vjp_fd / (2.0e0 * h)

    abs_error = abs(vjp_fd - vjp_ad)
    abs_reference = max(abs(vjp_ad), abs(vjp_fd), 1.0e-12)
    relative_error = abs_error / abs_reference
    if (relative_error > fail_tol) stop 1
  end do  ! uplo loop


  write (*, '(1x,a,es12.4)') 'Max rel err (VJP vs FD): ', relative_error

end program test_cspsvx_b
