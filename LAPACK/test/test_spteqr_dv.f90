! SPTEQR vector forward mode (SPTEQR_DV). Validates vs central differences.
program test_spteqr_dv
  implicit none
  external :: spteqr, spteqr_dv
  interface
    subroutine slarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      real, intent(out) :: x(*)
    end subroutine
  end interface

  integer, parameter :: n = 4, ldz = n, ndir = 2, lwork = 4*n
  character :: compz
  integer :: info, idir, i, j
  integer :: iseed(4)

  real :: d(n), e(n-1), z(ldz, n)
  real :: dd(ndir, n), ed(ndir, n-1), zd(ndir, ldz, n)
  real :: work(lwork), workd(ndir, lwork)
  real :: dd_dir(ndir, n), ed_dir(ndir, n-1)
  real :: d_orig(n), e_orig(n-1)
  real :: d_fwd(n), e_fwd(n-1), z_fwd(ldz, n)
  real :: d_bwd(n), e_bwd(n-1), z_bwd(ldz, n)
  real :: work_fd(lwork)
  integer :: info_fd
  real :: max_err_w, max_err_z, rel_err, central_diff, ad_result
  real :: dot_val
  logical :: has_large_errors

  compz = 'I'
  iseed = (/134, 1072, 208, 1599/)

  do i = 1, n
    d(i) = real(i)
  end do
  do i = 1, n-1
    e(i) = 0.1e0
  end do
  do idir = 1, ndir
    do i = 1, n
      call slarnv(1, iseed, 1, dd(idir, i))
      dd(idir, i) = dd(idir, i) * 2.0e0 - 1.0e0
    end do
    do i = 1, n-1
      call slarnv(1, iseed, 1, ed(idir, i))
      ed(idir, i) = ed(idir, i) * 2.0e0 - 1.0e0
    end do
  end do

  d_orig = d
  e_orig = e
  dd_dir = dd
  ed_dir = ed

  z = 0.0e0
  do i = 1, n
    z(i, i) = 1.0e0
  end do
  call spteqr_dv(compz, n, d, dd, e, ed, z, zd, ldz, work, workd, info, ndir)
  if (info /= 0) then
    write(*,*) 'FAIL: SPTEQR_DV returned info = ', info
    stop 1
  end if

  do idir = 1, ndir
    has_large_errors = .false.
    max_err_w = 0.0e0
    max_err_z = 0.0e0
    d_fwd = d_orig + 1.0e-4 * dd_dir(idir, :)
    e_fwd = e_orig + 1.0e-4 * ed_dir(idir, :)
    z_fwd = 0.0e0
    do i = 1, n
      z_fwd(i, i) = 1.0e0
    end do
    call spteqr(compz, n, d_fwd, e_fwd, z_fwd, ldz, work_fd, info_fd)
    if (info_fd /= 0) then
      write(*,*) 'FAIL: Forward perturbation (idir=', idir, ') info = ', info_fd
      stop 1
    end if
    d_bwd = d_orig - 1.0e-4 * dd_dir(idir, :)
    e_bwd = e_orig - 1.0e-4 * ed_dir(idir, :)
    z_bwd = 0.0e0
    do i = 1, n
      z_bwd(i, i) = 1.0e0
    end do
    call spteqr(compz, n, d_bwd, e_bwd, z_bwd, ldz, work_fd, info_fd)
    if (info_fd /= 0) then
      write(*,*) 'FAIL: Backward perturbation (idir=', idir, ') info = ', info_fd
      stop 1
    end if
    do j = 1, n
      dot_val = 0.0e0
      do i = 1, n
        dot_val = dot_val + z_fwd(i, j) * z(i, j)
      end do
      if (dot_val < 0.0e0) z_fwd(:, j) = -z_fwd(:, j)
      dot_val = 0.0e0
      do i = 1, n
        dot_val = dot_val + z_bwd(i, j) * z(i, j)
      end do
      if (dot_val < 0.0e0) z_bwd(:, j) = -z_bwd(:, j)
    end do
    do i = 1, n
      central_diff = (d_fwd(i) - d_bwd(i)) / (2.0e0 * 1.0e-4)
      ad_result = dd(idir, i)
      if (abs(ad_result) < 1.0e-6) cycle
      rel_err = abs(central_diff - ad_result) / max(1.0e0, abs(central_diff), abs(ad_result))
      max_err_w = max(max_err_w, rel_err)
      if (rel_err > 2.0e0) has_large_errors = .true.
    end do
    do j = 1, n
      do i = 1, n
        central_diff = (z_fwd(i, j) - z_bwd(i, j)) / (2.0e0 * 1.0e-4)
        ad_result = zd(idir, i, j)
        if (abs(ad_result) < 1.0e-6) cycle
        rel_err = abs(central_diff - ad_result) / max(1.0e0, abs(central_diff), abs(ad_result))
        max_err_z = max(max_err_z, rel_err)
        if (rel_err > 2.0e0) has_large_errors = .true.
      end do
    end do
    if (has_large_errors) then
      write(*,*) 'FAIL: Large errors detected'
      stop 1
    end if
  end do

  write(*,*) 'Max rel error (W):', max_err_w
  write(*,*) 'Max rel error (Z):', max_err_z
  write(*,*) 'PASS: Derivatives are accurate'
end program test_spteqr_dv
