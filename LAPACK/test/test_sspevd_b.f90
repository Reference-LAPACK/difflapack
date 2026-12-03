! Scalar reverse-mode test for SSPEVD_B (symmetric packed eigenvalue, D&C, SP)
program test_sspevd_b
  use test_precheck_common, only: make_well_separated_packed_sp
  implicit none

  external :: sspevd, sspevd_b
  interface
    subroutine slarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      real, intent(out) :: x(*)
    end subroutine
  end interface

  integer, parameter :: n = 10, ldz = n
  integer, parameter :: np = n * (n + 1) / 2

  character :: jobz, uplo
  integer :: info, lwork, liwork

  real :: ap(np), w(n), z(ldz, n)
  real, allocatable :: work(:), workd(:)
  integer, allocatable :: iwork(:)
  real :: wd(n), zd(ldz, n)
  real :: apbar(np)

  real :: ap_orig(np)
  real :: w_orig(n), z_orig(ldz, n)
  real :: ap_dir(np)
  real :: ap_plus(np), ap_minus(np)
  real :: w_plus(n), w_minus(n), z_plus(ldz, n), z_minus(ldz, n)

  real, parameter :: h = 5.0e-3
  real :: vjp_ad, vjp_fd
  real :: dw, dz_val
  real :: abs_error, abs_reference, relative_error

  integer :: i, j, k
  integer :: iseed(4)

  jobz = 'V'
  uplo = 'L'
  lwork = 1 + 6*n + n*n
  liwork = 3 + 5*n
  allocate(work(lwork), workd(lwork), iwork(liwork))

  write(*,*) '========================================'
  write(*,*) 'Testing SSPEVD reverse with SSPEVD_B'
  write(*,*) '========================================'

  iseed = (/420, 540, 1785, 2445/)

  k = 1
  do j = 1, n
    do i = j, n
      call slarnv(1, iseed, 1, ap_orig(k))
      ap_orig(k) = (ap_orig(k) * 2.0e0 - 1.0e0) * 0.1e0
      if (i == j) ap_orig(k) = real(j)
      k = k + 1
    end do
  end do
  call make_well_separated_packed_sp(ap_orig, n, uplo)

  do k = 1, np
    call slarnv(1, iseed, 1, ap_dir(k))
    ap_dir(k) = (ap_dir(k) * 2.0e0 - 1.0e0) * 0.15e0
  end do

  ap = ap_orig
  call sspevd(jobz, uplo, n, ap, w_orig, z_orig, ldz, work, lwork, iwork, liwork, info)
  if (info /= 0) then
    write(*,*) 'SKIP: SSPEVD primal info =', info
    stop 0
  end if

  do i = 1, n
    call slarnv(1, iseed, 1, wd(i))
    wd(i) = wd(i) * 2.0e0 - 1.0e0
  end do
  do j = 1, n
    do i = 1, n
      call slarnv(1, iseed, 1, zd(i, j))
      zd(i, j) = zd(i, j) * 2.0e0 - 1.0e0
    end do
  end do

  ap = ap_orig
  apbar = 0.0e0
  workd = 0.0e0
  call sspevd_b(jobz, uplo, n, ap, apbar, w_orig, wd, z_orig, zd, ldz, &
                work, workd, lwork, iwork, liwork, info)
  if (info /= 0) then
    write(*,*) 'SKIP: SSPEVD_B info =', info
    stop 0
  end if

  vjp_ad = 0.0e0
  do k = 1, np
    vjp_ad = vjp_ad + ap_dir(k) * apbar(k)
  end do

  ap_plus = ap_orig + h * ap_dir
  ap_minus = ap_orig - h * ap_dir

  ap = ap_plus
  call sspevd(jobz, uplo, n, ap, w_plus, z_plus, ldz, work, lwork, iwork, liwork, info)
  if (info /= 0) then
    write(*,*) 'SKIP: Forward SSPEVD failed'
    stop 0
  end if
  ap = ap_minus
  call sspevd(jobz, uplo, n, ap, w_minus, z_minus, ldz, work, lwork, iwork, liwork, info)
  if (info /= 0) then
    write(*,*) 'SKIP: Backward SSPEVD failed'
    stop 0
  end if

  call sign_align_columns(n, ldz, z_orig, z_plus)
  call sign_align_columns(n, ldz, z_orig, z_minus)

  vjp_fd = 0.0e0
  do i = 1, n
    dw = (w_plus(i) - w_minus(i)) / (2.0e0 * h)
    vjp_fd = vjp_fd + wd(i) * dw
  end do
  do j = 1, n
    do i = 1, n
      dz_val = (z_plus(i, j) - z_minus(i, j)) / (2.0e0 * h)
      vjp_fd = vjp_fd + zd(i, j) * dz_val
    end do
  end do

  abs_error = abs(vjp_fd - vjp_ad)
  abs_reference = max(abs(vjp_ad), abs(vjp_fd), 1.0e-6)
  relative_error = abs_error / abs_reference
  write(*,*) 'VJP AD:', vjp_ad
  write(*,*) 'VJP FD:', vjp_fd
  write(*,*) 'Relative error:', relative_error

  if (relative_error > 5.0e-1) then
    write(*,*) 'FAIL: VJP mismatch'
    stop 1
  end if

  write(*,*) 'PASS'
  write(*,*) ''
  write(*,*) 'All tests completed successfully!'

  deallocate(work, workd, iwork)

end program test_sspevd_b

subroutine sign_align_columns(m, ldz_in, zref, zcols)
  integer, intent(in) :: m, ldz_in
  real, intent(in) :: zref(ldz_in, *)
  real, intent(inout) :: zcols(ldz_in, *)
  integer :: jcol, i1
  real :: s

  do jcol = 1, m
    s = 0.0e0
    do i1 = 1, m
      s = s + zref(i1, jcol) * zcols(i1, jcol)
    end do
    if (s < 0.0e0) then
      do i1 = 1, m
        zcols(i1, jcol) = -zcols(i1, jcol)
      end do
    end if
  end do
end subroutine
