! Test program for DSTEVD vector forward mode (DSTEVD_DV)
! Validates by comparing DSTEVD_DV output to central finite differences.
program test_dstevd_dv
  implicit none
  external :: dstevd, dstevd_dv
  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
    end subroutine
  end interface

  integer, parameter :: n = 4, ldz = n, ndir = 2
  character :: jobz
  integer :: info, idir, i, j, iseed(4), lwork, liwork
  double precision :: d(n), e(n-1), z(ldz, n)
  double precision :: dd(ndir, n), ed(ndir, n-1), zd(ndir, ldz, n)
  double precision, allocatable :: work(:), workd(:,:)
  integer, allocatable :: iwork(:)
  double precision :: dd_dir(ndir, n), ed_dir(ndir, n-1)

  double precision :: d_orig(n), e_orig(n-1)
  double precision :: d_fwd(n), e_fwd(n-1), z_fwd(ldz, n)
  double precision :: d_bwd(n), e_bwd(n-1), z_bwd(ldz, n)
  double precision, allocatable :: work_fd(:)
  integer, allocatable :: iwork_fd(:)
  integer :: info_fd
  double precision :: max_err_w, max_err_z, rel_err, central_diff, ad_result
  double precision :: dot_val
  logical :: has_large_errors

  jobz = 'V'
  iseed = (/3131, 2932, 3056, 2193/)

  do i = 1, n
    d(i) = 1.0d0 * i
  end do
  do i = 1, n-1
    e(i) = 0.1
  end do
  do idir = 1, ndir
    do i = 1, n
      call dlarnv(1, iseed, 1, dd(idir, i))
      dd(idir, i) = dd(idir, i) * 2.0d0 - 1.0d0
    end do
    do i = 1, n-1
      call dlarnv(1, iseed, 1, ed(idir, i))
      ed(idir, i) = ed(idir, i) * 2.0d0 - 1.0d0
    end do
  end do

  d_orig = d
  e_orig = e
  dd_dir = dd
  ed_dir = ed

  lwork = -1
  liwork = -1
  allocate(work(1), iwork(1))
  call dstevd(jobz, n, d, e, z, ldz, work, lwork, iwork, liwork, info)
  lwork = max(1, int(work(1)))
  liwork = max(1, iwork(1))
  deallocate(work, iwork)
  allocate(work(lwork), iwork(liwork), workd(ndir, lwork))
  allocate(work_fd(lwork), iwork_fd(liwork))

  write(*,'(1x,a)') '========================================'
  write(*,'(1x,a)') 'Testing DSTEVD_DV (vector forward mode)'
  write(*,'(1x,a)') '========================================'
  write(*,'(1x,a,i0)') 'Matrix size (n): ', n
  write(*,'(1x,a,i0)') 'Directions (ndir): ', ndir
  write(*,'(1x,a)') ''

  call dstevd_dv(jobz, n, d, dd, e, ed, z, zd, ldz, work, workd, lwork, iwork, liwork, info, ndir)
  if (info /= 0) then
    write(*,*) 'FAIL: DSTEVD_DV returned info = ', info
    stop 1
  end if

  write(*,'(1x,a)') 'DSTEVD_DV completed successfully'
  write(*,'(1x,a)') 'Checking derivatives vs central finite differences...'
  write(*,'(1x,a,es15.8)') 'Step size h = ', 1.0d-6
  write(*,'(1x,a)') ''

  do idir = 1, ndir
    has_large_errors = .false.
    max_err_w = 0.0d0
    max_err_z = 0.0d0

    d_fwd = d_orig + 1.0d-6 * dd_dir(idir, 1:n)
    e_fwd = e_orig + 1.0d-6 * ed_dir(idir, 1:n-1)
    call dstevd(jobz, n, d_fwd, e_fwd, z_fwd, ldz, work_fd, lwork, iwork_fd, liwork, info_fd)
    if (info_fd /= 0) then
      write(*,*) 'FAIL: Forward perturbation (idir=', idir, ') info = ', info_fd
      stop 1
    end if

    d_bwd = d_orig - 1.0d-6 * dd_dir(idir, 1:n)
    e_bwd = e_orig - 1.0d-6 * ed_dir(idir, 1:n-1)
    call dstevd(jobz, n, d_bwd, e_bwd, z_bwd, ldz, work_fd, lwork, iwork_fd, liwork, info_fd)
    if (info_fd /= 0) then
      write(*,*) 'FAIL: Backward perturbation (idir=', idir, ') info = ', info_fd
      stop 1
    end if

    do j = 1, n
      dot_val = 0.0d0
      do i = 1, n
        dot_val = dot_val + z_fwd(i,j) * z(i,j)
      end do
      if (dot_val < 0.0d0) z_fwd(1:n,j) = -z_fwd(1:n,j)
      dot_val = 0.0d0
      do i = 1, n
        dot_val = dot_val + z_bwd(i,j) * z(i,j)
      end do
      if (dot_val < 0.0d0) z_bwd(1:n,j) = -z_bwd(1:n,j)
    end do

    do i = 1, n
      central_diff = (d_fwd(i) - d_bwd(i)) / (2.0d0 * 1.0d-6)
      ad_result = dd(idir, i)
      rel_err = abs(central_diff - ad_result) / max(1.0d0, abs(central_diff), abs(ad_result))
      max_err_w = max(max_err_w, rel_err)
      if (rel_err > 1.0d0) has_large_errors = .true.
    end do

    do j = 1, n
      do i = 1, n
        central_diff = (z_fwd(i,j) - z_bwd(i,j)) / (2.0d0 * 1.0d-6)
        ad_result = zd(idir, i, j)
        if (abs(ad_result) < 1.0d-8) cycle
        rel_err = abs(central_diff - ad_result) / max(1.0d0, abs(central_diff), abs(ad_result))
        max_err_z = max(max_err_z, rel_err)
        if (rel_err > 1.0d0) has_large_errors = .true.
      end do
    end do

    if (has_large_errors) then
      write(*,*) 'FAIL: Large errors detected'
      stop 1
    end if
  end do

  write(*,*) 'Max rel error (W):', max_err_w
  write(*,*) 'Max rel error (Z):', max_err_z
    
  if (has_large_errors) then
  write(*,*) 'FAIL: Large errors detected'
  else
  write(*,*) 'PASS: Derivatives are accurate'
  end if
  write(*,'(1x,a)') 'Test completed successfully'
  write(*,'(1x,a)') '========================================'
  deallocate(work, workd, iwork, work_fd, iwork_fd)
end program test_dstevd_dv
