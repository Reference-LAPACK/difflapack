! Test program for SSTEDC vector forward mode (SSTEDC_DV)
! Validates by comparing SSTEDC_DV output to central finite differences.
program test_sstedc_dv
  implicit none
  external :: sstedc, sstedc_dv
  interface
    subroutine slarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      real, intent(out) :: x(*)
    end subroutine
  end interface

  integer, parameter :: n = 4, ldz = n, ndir = 2
  character :: compz
  integer :: info, idir, i, j, lwork, liwork
  integer :: iseed(4)
  real :: d(n), e(n-1), z(ldz, n)
  real :: dd(ndir, n), ed(ndir, n-1), zd(ndir, ldz, n)
  real, allocatable :: work(:), workd(:,:)
  integer, allocatable :: iwork(:)
  real :: d_orig(n), e_orig(n-1), dd_dir(ndir, n), ed_dir(ndir, n-1)
  real :: d_fwd(n), e_fwd(n-1), z_fwd(ldz, n)
  real :: d_bwd(n), e_bwd(n-1), z_bwd(ldz, n)
  real, allocatable :: work_fd(:)
  integer, allocatable :: iwork_fd(:)
  integer :: info_fd
  real :: max_err_w, max_err_z, rel_err, central_diff, ad_result, dot_val
  logical :: has_large_errors

  compz = 'V'
  iseed = (/1528, 3743, 216, 1523/)
  lwork = -1
  liwork = -1
  allocate(work(1), iwork(1))
  call sstedc(compz, n, d, e, z, ldz, work, lwork, iwork, liwork, info)
  lwork = max(1, int(work(1)))
  liwork = max(1, iwork(1))
  deallocate(work, iwork)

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

  allocate(work(lwork), workd(ndir, lwork), iwork(liwork))
  allocate(work_fd(lwork), iwork_fd(liwork))

  call sstedc_dv(compz, n, d, dd, e, ed, z, zd, ldz, work, workd, lwork, iwork, liwork, info, ndir)
  if (info /= 0) then
    write(*,*) 'FAIL: SSTEDC_DV returned info = ', info
    stop 1
  end if

  do idir = 1, ndir
    has_large_errors = .false.
    max_err_w = 0.0e0
    max_err_z = 0.0e0
    d_fwd = d_orig + 1.0e-3 * dd_dir(idir, 1:n)
    e_fwd = e_orig + 1.0e-3 * ed_dir(idir, 1:n-1)
    call sstedc(compz, n, d_fwd, e_fwd, z_fwd, ldz, work_fd, lwork, iwork_fd, liwork, info_fd)
    if (info_fd /= 0) then
      write(*,*) 'FAIL: Forward perturbation info = ', info_fd
      stop 1
    end if
    d_bwd = d_orig - 1.0e-3 * dd_dir(idir, 1:n)
    e_bwd = e_orig - 1.0e-3 * ed_dir(idir, 1:n-1)
    call sstedc(compz, n, d_bwd, e_bwd, z_bwd, ldz, work_fd, lwork, iwork_fd, liwork, info_fd)
    if (info_fd /= 0) then
      write(*,*) 'FAIL: Backward perturbation info = ', info_fd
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
      central_diff = (d_fwd(i) - d_bwd(i)) / (2.0e0 * 1.0e-3)
      ad_result = dd(idir, i)
      if (abs(ad_result) < 1.0e-6) cycle
      rel_err = abs(central_diff - ad_result) / max(abs(ad_result), 1.0e-10)
      max_err_w = max(max_err_w, rel_err)
      if (rel_err > 5.0e-1) has_large_errors = .true.
    end do
    do j = 1, n
      do i = 1, n
        central_diff = (z_fwd(i,j) - z_bwd(i,j)) / (2.0e0 * 1.0e-3)
        ad_result = zd(idir, i, j)
        if (abs(ad_result) < 1.0e-6) cycle
        rel_err = abs(central_diff - ad_result) / max(abs(ad_result), 1.0e-10)
        max_err_z = max(max_err_z, rel_err)
        if (rel_err > 5.0e-1) has_large_errors = .true.
      end do
    end do
    if (has_large_errors) then
      write(*,*) 'FAIL: idir=', idir, ' large errors'
      stop 1
    end if
  end do

  write(*,*) 'Max rel error (W):', max_err_w; write(*,*) 'Max rel error (Z):', max_err_z
  if (has_large_errors) then; write(*,*) 'FAIL'; stop 1; else; write(*,*) 'PASS'; end if
  deallocate(work, workd, iwork, work_fd, iwork_fd)
end program test_sstedc_dv
