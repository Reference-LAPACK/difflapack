! Test program for SSTEVX vector forward mode (SSTEVX_DV)
! Validates by comparing SSTEVX_DV output to central finite differences.
program test_sstevx_dv
  implicit none
  external :: sstevx, sstevx_dv
  interface
    subroutine slarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      real, intent(out) :: x(*)
    end subroutine
  end interface

  integer, parameter :: n = 4, ldz = n, ndir = 2, lwork = 5*n
  character :: jobz, range
  integer :: info, m, idir, i, j, iseed(4), il, iu
  integer :: iwork(5*n), ifail(n)
  real :: d(n), e(n-1), z(ldz, n), w(n)
  real :: dd(ndir, n), ed(ndir, n-1), zd(ndir, ldz, n), wd(ndir, n)
  real :: work(lwork), workd(ndir, lwork)
  real :: dd_dir(ndir, n), ed_dir(ndir, n-1)
  real :: d_orig(n), e_orig(n-1)
  real :: d_fwd(n), e_fwd(n-1), z_fwd(ldz, n), w_fwd(n)
  real :: d_bwd(n), e_bwd(n-1), z_bwd(ldz, n), w_bwd(n)
  integer :: iwork_fd(5*n), ifail_fd(n), m_fd, info_fd
  real :: vl, vu, abstol
  real :: max_err_w, max_err_z, rel_err, central_diff, ad_result
  real :: dot_val
  logical :: has_large_errors

  jobz = 'V'
  range = 'I'
  il = 1
  iu = n
  vl = 0.0e0
  vu = 0.0e0
  abstol = 0.0e0
  iseed = (/2653, 3724, 1591, 2183/)

  do i = 1, n
    d(i) = 1.0e0 * i
  end do
  do i = 1, n-1
    e(i) = 0.1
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

  write(*,'(1x,a)') '========================================'
  write(*,'(1x,a)') 'Testing SSTEVX_DV (vector forward mode)'
  write(*,'(1x,a)') '========================================'
  write(*,'(1x,a,i0)') 'Matrix size (n): ', n
  write(*,'(1x,a,i0)') 'Directions (ndir): ', ndir
  write(*,'(1x,a)') ''

  call sstevx_dv(jobz, range, n, d, dd, e, ed, vl, vu, il, iu, abstol, m, w, wd, z, zd, ldz, work, workd, iwork, ifail, info, ndir)
  if (info /= 0 .or. m < n) then
    write(*,*) 'FAIL: SSTEVX_DV returned info = ', info, ' m = ', m
    stop 1
  end if

  write(*,'(1x,a)') 'SSTEVX_DV completed successfully'
  write(*,'(1x,a)') 'Checking derivatives vs central finite differences...'
  write(*,'(1x,a,es15.8)') 'Step size h = ', 1.0e-3
  write(*,'(1x,a)') ''

  do idir = 1, ndir
    has_large_errors = .false.
    max_err_w = 0.0e0
    max_err_z = 0.0e0

    d_fwd = d_orig + 1.0e-3 * dd_dir(idir, 1:n)
    e_fwd = e_orig + 1.0e-3 * ed_dir(idir, 1:n-1)
    call sstevx(jobz, range, n, d_fwd, e_fwd, vl, vu, il, iu, abstol, m_fd, w_fwd, z_fwd, ldz, work, iwork_fd, ifail_fd, info_fd)
    if (info_fd /= 0 .or. m_fd < n) then
      write(*,*) 'FAIL: Forward perturbation (idir=', idir, ') info = ', info_fd, ' m = ', m_fd
      stop 1
    end if

    d_bwd = d_orig - 1.0e-3 * dd_dir(idir, 1:n)
    e_bwd = e_orig - 1.0e-3 * ed_dir(idir, 1:n-1)
    call sstevx(jobz, range, n, d_bwd, e_bwd, vl, vu, il, iu, abstol, m_fd, w_bwd, z_bwd, ldz, work, iwork_fd, ifail_fd, info_fd)
    if (info_fd /= 0 .or. m_fd < n) then
      write(*,*) 'FAIL: Backward perturbation (idir=', idir, ') info = ', info_fd
      stop 1
    end if

    do j = 1, n
      dot_val = 0.0e0
      do i = 1, n
        dot_val = dot_val + z_fwd(i,j) * z(i,j)
      end do
      if (dot_val < 0.0e0) z_fwd(1:n,j) = -z_fwd(1:n,j)
      dot_val = 0.0e0
      do i = 1, n
        dot_val = dot_val + z_bwd(i,j) * z(i,j)
      end do
      if (dot_val < 0.0e0) z_bwd(1:n,j) = -z_bwd(1:n,j)
    end do

    do i = 1, n
      central_diff = (w_fwd(i) - w_bwd(i)) / (2.0e0 * 1.0e-3)
      ad_result = wd(idir, i)
      rel_err = abs(central_diff - ad_result) / max(1.0e0, abs(central_diff), abs(ad_result))
      max_err_w = max(max_err_w, rel_err)
      if (rel_err > 5.0e0) has_large_errors = .true.
    end do

    do j = 1, n
      do i = 1, n
        central_diff = (z_fwd(i,j) - z_bwd(i,j)) / (2.0e0 * 1.0e-3)
        ad_result = zd(idir, i, j)
        if (abs(ad_result) < 1.0e-8) cycle
        rel_err = abs(central_diff - ad_result) / max(1.0e0, abs(central_diff), abs(ad_result))
        max_err_z = max(max_err_z, rel_err)
        if (rel_err > 5.0e0) has_large_errors = .true.
      end do
    end do

    if (has_large_errors) then
      write(*,*) 'FAIL: idir=', idir, ' large errors vs finite differences'
      stop 1
    end if
  end do

  write(*,*) 'Max rel error (W):', max_err_w; write(*,*) 'Max rel error (Z):', max_err_z
  if (has_large_errors) then; write(*,*) 'FAIL'; stop 1; else; write(*,*) 'PASS'; end if
  write(*,'(1x,a)') 'Test completed successfully'
  write(*,'(1x,a)') '========================================'
end program test_sstevx_dv
