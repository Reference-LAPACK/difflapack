! Reverse test for SPPSVX_B.
program test_sppsvx_b
  use lapack_linear_test_helpers, only: lapack_strict_check_sppsvx
  implicit none

  integer, parameter :: n = 5, nrhs = 2, ldb = n, ldx = n
  integer, parameter :: npack = n * (n + 1) / 2
  real, parameter :: h = 1.0e-4
  character(len=1), parameter :: fact = 'N'
  character(len=1) :: uplo
  character(len=1) :: uplo_values(2)
  integer :: uplo_idx
  real :: ap_temp(n*(n+1)/2)

  integer, parameter :: strict_mat_max_try = 128
  integer :: strict_try, info, info_fd, i, j, kk
  integer :: iwork(n), iseed(4)
  logical :: strict_ok
  real :: rval(1), vjp_ad, vjp_fd, j_p, j_m, rel_err
  real :: ap(npack), afp(npack), b(ldb, nrhs), x(ldx, nrhs)
  real :: adb(npack), bdb(ldb, nrhs), x_bar(ldb, nrhs)
  real :: ap_orig(npack), b_orig(ldb, nrhs)
  real :: ap_dir(npack), b_dir(ldb, nrhs)
  real :: ap_p(npack), ap_m(npack), b_p(ldb, nrhs), b_m(ldb, nrhs)
  real :: s(n), work(3 * n), ferr(nrhs), berr(nrhs), rcond
  real :: afp_w(npack), x_fd(ldx, nrhs)
  character(len=1) :: equed

  external :: sppsvx, sppsvx_b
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
      iseed = (/2720, MOD(1915+(42 + strict_try - 1)*7, 4096), MOD(845+(42 + strict_try - 1)*13, 4096), 2*MOD(1493+(42 + strict_try - 1)*19, 2048)+1/)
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
          ap_dir(kk) = (rval(1) * 2.0e0 - 1.0e0) * 0.08e0
        end do
      end do
      ! Convert ap_dir from L to U format if needed
      if (uplo == 'U') then
        ap_temp = ap_dir
        ap_dir = 0.0e0
        do j = 1, n
          do i = 1, j
            ap_dir(i + j*(j-1)/2) = ap_temp(j + (2*n-i)*(i-1)/2)
          end do
        end do
      end if
      do j = 1, nrhs
        do i = 1, n
          call slarnv(1, iseed, 1, rval)
          b_orig(i, j) = rval(1) * 2.0e0 - 1.0e0
        end do
      end do
      do j = 1, nrhs
        do i = 1, n
          call slarnv(1, iseed, 1, rval)
          b_dir(i, j) = rval(1) * 2.0e0 - 1.0e0
        end do
      end do
      do j = 1, nrhs
        do i = 1, n
          call slarnv(1, iseed, 1, rval)
          x_bar(i, j) = rval(1) * 2.0e0 - 1.0e0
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
    end if

      strict_ok = lapack_strict_check_sppsvx(uplo, n, ap_orig)
      if (strict_ok) exit
    end do
    if (.not. strict_ok) stop 1

    ap = ap_orig
    afp = 0.0e0
    b = b_orig
    equed = 'N'
    call sppsvx(fact, uplo, n, nrhs, ap, afp, equed, s, b, ldb, x, ldx, rcond, ferr, berr, work, iwork, info)
    if (info /= 0) stop 0

    bdb = x_bar
    call sppsvx_b(uplo, n, nrhs, afp, adb, x, bdb, ldx, ldb, info)
    if (info /= 0) stop 0

    vjp_ad = 0.0e0
    do kk = 1, npack
      vjp_ad = vjp_ad + adb(kk) * ap_dir(kk)
    end do
    do j = 1, nrhs
      do i = 1, n
        vjp_ad = vjp_ad + bdb(i, j) * b_dir(i, j)
      end do
    end do

    ap_p = ap_orig + h * ap_dir
    b_p = b_orig + h * b_dir
    afp_w = 0.0e0
    equed = 'N'
    call sppsvx(fact, uplo, n, nrhs, ap_p, afp_w, equed, s, b_p, ldb, x_fd, ldx, rcond, ferr, berr, work, iwork, info_fd)
    if (info_fd /= 0) stop 0
    j_p = sum(x_fd(:, 1:nrhs) * x_bar(:, 1:nrhs))

    ap_m = ap_orig - h * ap_dir
    b_m = b_orig - h * b_dir
    afp_w = 0.0e0
    equed = 'N'
    call sppsvx(fact, uplo, n, nrhs, ap_m, afp_w, equed, s, b_m, ldb, x_fd, ldx, rcond, ferr, berr, work, iwork, info_fd)
    if (info_fd /= 0) stop 0
    j_m = sum(x_fd(:, 1:nrhs) * x_bar(:, 1:nrhs))

    vjp_fd = (j_p - j_m) / (2.0e0 * h)
    rel_err = abs(vjp_fd - vjp_ad) / max(abs(vjp_ad), abs(vjp_fd), 1.0e-12)
    write (*, '(1x,a,es12.4)') 'Rel err VJP: ', rel_err
    if (rel_err > 5.0e-2) stop 1
    write (*, '(1x,a)') 'PASS.'
  end do  ! uplo loop

end program test_sppsvx_b
