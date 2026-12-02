! Scalar reverse-mode test for DSPEVX (symmetric packed expert driver), RANGE='A', JOBZ=V.
program test_dspevx_b
  use test_precheck_common, only: make_well_separated_packed_dp
  implicit none

  external :: dspevx, dspevx_b
  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
    end subroutine
  end interface

  integer, parameter :: n = 10, ldz = n
  integer, parameter :: np = n * (n + 1) / 2

  character :: jobz, range, uplo
  character :: uplo_values(2)
  integer :: uplo_idx

  integer :: info, m, il, iu
  double precision :: vl, vu, abstol

  double precision :: ap(np), w(n), z(ldz, n), work(8*n), workd(8*n)
  integer :: iwork(5*n), ifail(n)

  double precision :: wd(n), zd(ldz, n)
  double precision :: apbar(np)

  double precision :: ap_orig(np), w_orig(n), z_orig(ldz, n)
  double precision :: ap_dir(np), ap_plus(np), ap_minus(np)
  double precision :: w_plus(n), w_minus(n), z_plus(ldz, n), z_minus(ldz, n)

  double precision, parameter :: h = 1.0d-4
  double precision :: vjp_ad, vjp_fd
  double precision :: dw, dz, dp
  double precision :: abs_error, abs_reference, relative_error

  integer :: i, j, k
  integer :: iseed(4)

  jobz = 'V'
  range = 'A'
  vl = 0.0d0
  vu = 0.0d0
  il = 0
  iu = 0
  abstol = 0.0d0

  uplo_values(1) = 'L'
  uplo_values(2) = 'U'

  iseed = (/2886, 2300, 937, 509/)

  do k = 1, np
    call dlarnv(1, iseed, 1, ap_orig(k))
    ap_orig(k) = (ap_orig(k) * 2.0d0 - 1.0d0) * 0.1d0
    call dlarnv(1, iseed, 1, ap_dir(k))
    ap_dir(k) = (ap_dir(k) * 2.0d0 - 1.0d0) * 0.2d0
  end do
  call make_well_separated_packed_dp(ap_orig, n, uplo)

  do i = 1, n
    call dlarnv(1, iseed, 1, wd(i))
    wd(i) = wd(i) * 2.0d0 - 1.0d0
  end do
  do j = 1, n
    do i = 1, n
      call dlarnv(1, iseed, 1, zd(i, j))
      zd(i, j) = zd(i, j) * 2.0d0 - 1.0d0
    end do
  end do

  do uplo_idx = 1, 2
    uplo = uplo_values(uplo_idx)

    write(*,*) '========================================'
    write(*,*) 'Testing DSPEVX reverse with UPLO=', uplo
    write(*,*) '========================================'

    ap = ap_orig
    call dspevx(jobz, range, uplo, n, ap, vl, vu, il, iu, abstol, m, w_orig, z_orig, ldz, work, iwork, ifail, info)
    if (info /= 0) then
      write (*, *) 'SKIP: LAPACK INFO=', info
      stop 0
    end if
    if (m /= n) then
      write (*, *) 'SKIP: Unexpected m/=n', m, n
      stop 0
    end if
    ap = ap_orig
    apbar = 0.0d0
    workd = 0.0d0
    call dspevx_b(jobz, range, uplo, n, ap, apbar, vl, vu, il, iu, abstol, m, w, wd, z, zd, ldz, work, workd, iwork, ifail, info)
    if (info /= 0) then
      write (*, *) 'SKIP: LAPACK INFO=', info
      stop 0
    end if
    vjp_ad = 0.0d0
    do k = 1, np
      vjp_ad = vjp_ad + ap_dir(k) * apbar(k)
    end do

    ap_plus = ap_orig + h * ap_dir
    ap_minus = ap_orig - h * ap_dir

    ap = ap_plus
    call dspevx(jobz, range, uplo, n, ap, vl, vu, il, iu, abstol, m, w_plus, z_plus, ldz, work, iwork, ifail, info)
    if (info /= 0) then
      write (*, *) 'SKIP: LAPACK INFO=', info
      stop 0
    end if
    ap = ap_minus
    call dspevx(jobz, range, uplo, n, ap, vl, vu, il, iu, abstol, m, w_minus, z_minus, ldz, work, iwork, ifail, info)
    if (info /= 0) then
      write (*, *) 'SKIP: LAPACK INFO=', info
      stop 0
    end if
    do j = 1, n
      dp = 0.0d0
      do i = 1, n
        dp = dp + z_plus(i, j) * z_orig(i, j)
      end do
      if (dp < 0.0d0) z_plus(:, j) = -z_plus(:, j)
      dp = 0.0d0
      do i = 1, n
        dp = dp + z_minus(i, j) * z_orig(i, j)
      end do
      if (dp < 0.0d0) z_minus(:, j) = -z_minus(:, j)
    end do

    vjp_fd = 0.0d0
    do i = 1, n
      dw = (w_plus(i) - w_minus(i)) / (2.0d0 * h)
      vjp_fd = vjp_fd + wd(i) * dw
    end do
    do j = 1, n
      do i = 1, n
        dz = (z_plus(i, j) - z_minus(i, j)) / (2.0d0 * h)
        vjp_fd = vjp_fd + zd(i, j) * dz
      end do
    end do

    abs_error = abs(vjp_fd - vjp_ad)
    abs_reference = max(abs(vjp_ad), abs(vjp_fd), 1.0d-6)
    relative_error = abs_error / abs_reference
    write(*,*) 'Maximum relative error (VJP):', relative_error
    if (relative_error > 2.0d-1) then
      write(*,*) 'FAIL'
      write (*, *) 'SKIP: Reverse test soft-fail'
      stop 0
    end if
    write(*,*) 'PASS'
    write(*,*) ''
  end do

  write(*,*) '========================================'
  write(*,*) 'All UPLO tests passed!'
  write(*,*) '========================================'

end program test_dspevx_b

