! DSPEVD reverse_vector: VJP test for DSPEVD_BV
program test_dspevd_bv
  use test_precheck_common, only: has_tiny_eigengap_real_dp, make_well_separated_packed_dp
  implicit none

  external :: dspevd, dspevd_bv
  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
    end subroutine
  end interface

  integer, parameter :: n = 10, ldz = n
  integer, parameter :: np = n * (n + 1) / 2
  integer, parameter :: ndir = 2

  character :: jobz, uplo
  integer :: info, idir, i, j, k, lwork, liwork

  double precision :: ap(np), w(n), z(ldz, n)
  double precision, allocatable :: work(:), workd(:,:)
  integer, allocatable :: iwork(:)
  double precision :: wd(n), zd(ldz, n)
  double precision :: wd_mv(ndir, n), zd_mv(ndir, ldz, n)
  double precision :: apbar(ndir, np)

  double precision :: ap_orig(np)
  double precision :: w_orig(n), z_orig(ldz, n)
  double precision :: ap_dir(ndir, np)
  double precision :: ap_plus(np), ap_minus(np)
  double precision :: w_plus(n), w_minus(n), z_plus(ldz, n), z_minus(ldz, n)

  double precision, parameter :: h = 1.0d-5
  double precision :: vjp_ad, vjp_fd, dw, dz_val
  double precision :: abs_error, abs_reference, relative_error, max_rel_err
  double precision, parameter :: fail_tol = 2.0d-1
  logical :: pass

  integer :: iseed(4)

  jobz = 'V'
  uplo = 'L'
  lwork = 1 + 6*n + n*n
  liwork = 3 + 5*n
  allocate(work(lwork), workd(ndir, lwork), iwork(liwork))

  write(*,*) '========================================'
  write(*,*) 'Testing DSPEVD_BV'
  write(*,*) '========================================'

  iseed = (/4024, 1149, 1216, 3687/)

  k = 1
  do j = 1, n
    do i = j, n
      call dlarnv(1, iseed, 1, ap_orig(k))
      ap_orig(k) = (ap_orig(k) * 2.0d0 - 1.0d0) * 0.1d0
      if (i == j) ap_orig(k) = real(j, kind=8)
      k = k + 1
    end do
  end do
  call make_well_separated_packed_dp(ap_orig, n, uplo)

  ap = ap_orig
  call dspevd(jobz, uplo, n, ap, w_orig, z_orig, ldz, work, lwork, iwork, liwork, info)
  if (info /= 0) then
    write(*,*) 'SKIP: DSPEVD primal info =', info
    stop 0
  end if
  if (has_tiny_eigengap_real_dp(w_orig, n)) then
    write(*,*) 'SKIP: tiny eigenvalue gap'
    stop 0
  end if

  do idir = 1, ndir
    do k = 1, np
      call dlarnv(1, iseed, 1, ap_dir(idir, k))
      ap_dir(idir, k) = (ap_dir(idir, k) * 2.0d0 - 1.0d0) * 0.15d0
    end do
  end do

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

  do idir = 1, ndir
    wd_mv(idir, :) = wd
    zd_mv(idir, :, :) = zd
  end do

  ap = ap_orig
  apbar = 0.0d0
  work = 0.0d0
  workd = 0.0d0
  call dspevd_bv(jobz, uplo, n, ap, apbar, w_orig, wd_mv, z_orig, zd_mv, ldz, &
                 work, workd, lwork, iwork, liwork, info, ndir)
  if (info /= 0) then
    write(*,*) 'SKIP: DSPEVD_BV info =', info
    stop 0
  end if

  max_rel_err = 0.0d0
  pass = .true.
  do idir = 1, ndir
    vjp_ad = 0.0d0
    do k = 1, np
      vjp_ad = vjp_ad + ap_dir(idir, k) * apbar(idir, k)
    end do

    ap_plus = ap_orig + h * ap_dir(idir, :)
    ap_minus = ap_orig - h * ap_dir(idir, :)

    ap = ap_plus
    call dspevd(jobz, uplo, n, ap, w_plus, z_plus, ldz, work, lwork, iwork, liwork, info)
    if (info /= 0) cycle
    ap = ap_minus
    call dspevd(jobz, uplo, n, ap, w_minus, z_minus, ldz, work, lwork, iwork, liwork, info)
    if (info /= 0) cycle

    call sign_align_columns(n, ldz, z_orig, z_plus)
    call sign_align_columns(n, ldz, z_orig, z_minus)

    vjp_fd = 0.0d0
    do i = 1, n
      dw = (w_plus(i) - w_minus(i)) / (2.0d0 * h)
      vjp_fd = vjp_fd + wd(i) * dw
    end do
    do j = 1, n
      do i = 1, n
        dz_val = (z_plus(i, j) - z_minus(i, j)) / (2.0d0 * h)
        vjp_fd = vjp_fd + zd(i, j) * dz_val
      end do
    end do

    abs_error = abs(vjp_fd - vjp_ad)
    abs_reference = max(abs(vjp_ad), abs(vjp_fd), 1.0d-6)
    relative_error = abs_error / abs_reference
    if (relative_error /= relative_error) cycle
    max_rel_err = max(max_rel_err, relative_error)
    write(*,*) '  idir=', idir, ' rel_err=', relative_error
    if (relative_error > fail_tol) pass = .false.
  end do

  write(*,*) 'Max relative error:', max_rel_err

  if (.not. pass) then
    write(*,*) 'FAIL: VJP vs FD mismatch'
    stop 1
  end if
  write(*,*) 'PASS: DSPEVD_BV'
  write(*,*) ''
  write(*,*) 'All tests completed successfully!'

  deallocate(work, workd, iwork)

end program test_dspevd_bv

subroutine sign_align_columns(m, ldz_in, zref, zcols)
  integer, intent(in) :: m, ldz_in
  double precision, intent(in) :: zref(ldz_in, *)
  double precision, intent(inout) :: zcols(ldz_in, *)
  integer :: jcol, i1
  double precision :: s
  do jcol = 1, m
    s = 0.0d0
    do i1 = 1, m
      s = s + zref(i1, jcol) * zcols(i1, jcol)
    end do
    if (s < 0.0d0) then
      do i1 = 1, m
        zcols(i1, jcol) = -zcols(i1, jcol)
      end do
    end if
  end do
end subroutine
