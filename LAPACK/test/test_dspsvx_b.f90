! Reverse test for DSPSVX_B.
program test_dspsvx_b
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

  integer, parameter :: strict_mat_max_try = 128
  integer :: strict_try, info, info_fd, i, j, kk
  integer :: ipiv(n), iwork(n), iseed(4)
  logical :: strict_ok
  double precision :: rval(1), vjp_ad, vjp_fd, j_p, j_m, rel_err
  double precision :: ap(npack), afp(npack), b(ldb, nrhs), x(ldx, nrhs)
  double precision :: adb(npack), bdb(ldb, nrhs), x_bar(ldb, nrhs)
  double precision :: ap_orig(npack), b_orig(ldb, nrhs)
  double precision :: ap_dir(npack), b_dir(ldb, nrhs)
  double precision :: ap_p(npack), ap_m(npack), b_p(ldb, nrhs), b_m(ldb, nrhs)
  double precision :: work(3 * n), ferr(nrhs), berr(nrhs), rcond
  double precision :: afp_w(npack), x_fd(ldx, nrhs)

  external :: dspsvx, dspsvx_b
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

    strict_ok = .false.
    do strict_try = 1, strict_mat_max_try
      iseed = (/1098, MOD(1881+(42 + strict_try - 1)*7, 4096), MOD(2511+(42 + strict_try - 1)*13, 4096), 2*MOD(787+(42 + strict_try - 1)*19, 2048)+1/)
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
          ap_dir(kk) = (rval(1) * 2.0d0 - 1.0d0) * 0.08d0
        end do
      end do
      ! Convert ap_dir from L to U format if needed
      if (uplo == 'U') then
        ap_temp = ap_dir
        ap_dir = 0.0d0
        do j = 1, n
          do i = 1, j
            ap_dir(i + j*(j-1)/2) = ap_temp(j + (2*n-i)*(i-1)/2)
          end do
        end do
      end if
      do j = 1, nrhs
        do i = 1, n
          call dlarnv(1, iseed, 1, rval)
          b_orig(i, j) = rval(1) * 2.0d0 - 1.0d0
        end do
      end do
      do j = 1, nrhs
        do i = 1, n
          call dlarnv(1, iseed, 1, rval)
          b_dir(i, j) = rval(1) * 2.0d0 - 1.0d0
        end do
      end do
      do j = 1, nrhs
        do i = 1, n
          call dlarnv(1, iseed, 1, rval)
          x_bar(i, j) = rval(1) * 2.0d0 - 1.0d0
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
    end if

      strict_ok = lapack_strict_check_dspsvx(uplo, n, ap_orig)
      if (strict_ok) exit
    end do
    if (.not. strict_ok) stop 1

    ap = ap_orig
    afp = 0.0d0
    b = b_orig
    call dspsvx(fact, uplo, n, nrhs, ap, afp, ipiv, b, ldb, x, ldx, rcond, ferr, berr, work, iwork, info)
    if (info /= 0) stop 0

    bdb = x_bar
    call dspsvx_b(uplo, n, nrhs, afp, adb, ipiv, x, bdb, ldx, ldb, info)
    if (info /= 0) stop 0

    vjp_ad = 0.0d0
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
    afp_w = 0.0d0
    call dspsvx(fact, uplo, n, nrhs, ap_p, afp_w, ipiv, b_p, ldb, x_fd, ldx, rcond, ferr, berr, work, iwork, info_fd)
    if (info_fd /= 0) stop 0
    j_p = 0.0d0
    do j = 1, nrhs
      do i = 1, n
        j_p = j_p + x_fd(i, j) * x_bar(i, j)
      end do
    end do

    ap_m = ap_orig - h * ap_dir
    b_m = b_orig - h * b_dir
    afp_w = 0.0d0
    call dspsvx(fact, uplo, n, nrhs, ap_m, afp_w, ipiv, b_m, ldb, x_fd, ldx, rcond, ferr, berr, work, iwork, info_fd)
    if (info_fd /= 0) stop 0
    j_m = 0.0d0
    do j = 1, nrhs
      do i = 1, n
        j_m = j_m + x_fd(i, j) * x_bar(i, j)
      end do
    end do

    vjp_fd = (j_p - j_m) / (2.0d0 * h)
    rel_err = abs(vjp_fd - vjp_ad) / max(abs(vjp_ad), abs(vjp_fd), 1.0d-12)
    write (*, '(1x,a,es12.4)') 'Rel err VJP: ', rel_err
    if (rel_err > 5.0d-3) stop 1
    write (*, '(1x,a)') 'PASS.'
  end do  ! uplo loop

end program test_dspsvx_b
