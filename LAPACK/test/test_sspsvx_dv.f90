! Vector forward for SSPSVX_DV.
program test_sspsvx_dv
  use lapack_linear_test_helpers, only: lapack_strict_check_sspsvx
  implicit none

  integer, parameter :: n = 5, nrhs = 2, ldb = n, ldx = n, ndir = 2
  integer, parameter :: npack = n * (n + 1) / 2
  real, parameter :: h = 1.0e-4
  character(len=1), parameter :: fact = 'N'
  character(len=1) :: uplo
  character(len=1) :: uplo_values(2)
  integer :: uplo_idx
  real :: ap_temp(n*(n+1)/2)

  integer, parameter :: strict_mat_max_try = 128
  integer :: strict_try, info, info_fd, i, j, kk, idir
  integer :: ipiv(n), iwork(n), iseed(4)
  logical :: strict_ok
  real :: rval(1), max_err, rel_err, central_diff
  real :: ap(npack), afp(npack), ad(ndir, npack), b(ldb, nrhs), x(ldx, nrhs), bd(ndir, ldb, nrhs)
  real :: ap_orig(npack), ad_orig(ndir, npack), b_orig(ldb, nrhs), bd_orig(ndir, ldb, nrhs)
  real :: work(3 * n), ferr(nrhs), berr(nrhs), rcond
  real :: ap_p(npack), ap_m(npack), b_p(ldb, nrhs), b_m(ldb, nrhs)
  real :: afp_w(npack), x_p(ldx, nrhs), x_m(ldx, nrhs)
  real :: bd_chk(ldb, nrhs)
  real :: apdir(npack)

  external :: sspsvx, sspsvx_dv, sspsvx_d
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
      iseed = (/831, MOD(1567+(42 + strict_try - 1)*7, 4096), MOD(2145+(42 + strict_try - 1)*13, 4096), 2*MOD(1038+(42 + strict_try - 1)*19, 2048)+1/)
      kk = 0
      do j = 1, n
        do i = j, n
          kk = kk + 1
          if (i == j) then
            if (mod(j, 2) == 0) then
              ap_orig(kk) = -2.5e0 * real(n)
            else
              ap_orig(kk) = 2.5e0 * real(n)
            end if
          else
            call slarnv(1, iseed, 1, rval)
            ap_orig(kk) = (rval(1) * 2.0e0 - 1.0e0) * 0.25e0
          end if
        end do
      end do
      do idir = 1, ndir
        kk = 0
        do j = 1, n
          do i = j, n
            kk = kk + 1
            call slarnv(1, iseed, 1, rval)
            ad_orig(idir, kk) = (rval(1) * 2.0e0 - 1.0e0) * 0.08e0
          end do
        end do
      end do
      do j = 1, nrhs
        do i = 1, n
          call slarnv(1, iseed, 1, rval)
          b_orig(i, j) = rval(1) * 2.0e0 - 1.0e0
        end do
      end do
      do idir = 1, ndir
        do j = 1, nrhs
          do i = 1, n
            call slarnv(1, iseed, 1, rval)
            bd_orig(idir, i, j) = rval(1) * 2.0e0 - 1.0e0
          end do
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

      strict_ok = lapack_strict_check_sspsvx(uplo, n, ap_orig)
      if (strict_ok) exit
    end do
    if (.not. strict_ok) stop 1

    ap = ap_orig
    afp = 0.0e0
    b = b_orig
    ad = ad_orig
    bd = bd_orig
    call sspsvx_dv(fact, uplo, n, nrhs, npack, ap, ad, afp, ipiv, b, ldb, x, ldx, rcond, ferr, berr, iwork, bd, ndir, info)
    if (info /= 0) stop 1

    do idir = 1, ndir
      bd_chk = bd_orig(idir, :, :)
      apdir(:) = ad_orig(idir, :)
      call sspsvx_d(uplo, n, nrhs, apdir, afp, ipiv, x, ldx, bd_chk, ldb, info)
      if (info /= 0) stop 1
      if (maxval(abs(bd_chk - bd(idir, :, :))) > 1.0e-4) stop 1
    end do

    max_err = 0.0e0
    do idir = 1, ndir
      do j = 1, nrhs
        do i = 1, n
          ap_p = ap_orig + h * ad_orig(idir, :)
          b_p = b_orig + h * bd_orig(idir, :, :)
          afp_w = 0.0e0
          call sspsvx(fact, uplo, n, nrhs, ap_p, afp_w, ipiv, b_p, ldb, x_p, ldx, rcond, ferr, berr, work, iwork, info_fd)
          if (info_fd /= 0) stop 0
          ap_m = ap_orig - h * ad_orig(idir, :)
          b_m = b_orig - h * bd_orig(idir, :, :)
          afp_w = 0.0e0
          call sspsvx(fact, uplo, n, nrhs, ap_m, afp_w, ipiv, b_m, ldb, x_m, ldx, rcond, ferr, berr, work, iwork, info_fd)
          if (info_fd /= 0) stop 0
          central_diff = (x_p(i, j) - x_m(i, j)) / (2.0e0 * h)
          if (abs(bd(idir, i, j)) > 1.0e-10) then
            rel_err = abs(central_diff - bd(idir, i, j)) / abs(bd(idir, i, j))
          else
            rel_err = abs(central_diff - bd(idir, i, j))
          end if
          max_err = max(max_err, rel_err)
          if (rel_err > 1.5e-1) stop 1
        end do
      end do
    end do
    write (*, '(1x,a,es12.4)') 'Max rel err: ', max_err
    write (*, '(1x,a)') 'PASS.'
  end do  ! uplo loop

end program test_sspsvx_dv
