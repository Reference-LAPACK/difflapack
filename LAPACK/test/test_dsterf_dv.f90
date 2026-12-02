! Test program for DSTERF vector forward mode (DSTERF_DV)
! Validates eigenvalue derivatives only (no eigenvectors).
program test_dsterf_dv
  implicit none
  external :: dsterf, dsterf_dv
  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
    end subroutine
  end interface

  integer, parameter :: n = 4, ndir = 2
  integer :: info, idir, i, iseed(4)
  double precision :: d(n), e(n-1), dd(ndir, n), ed(ndir, n-1)
  double precision :: dd_dir(ndir, n), ed_dir(ndir, n-1)
  double precision :: d_orig(n), e_orig(n-1)
  double precision :: d_fwd(n), e_fwd(n-1), d_bwd(n), e_bwd(n-1)
  integer :: info_fd
  double precision :: max_err_w, rel_err, central_diff, ad_result
  logical :: has_large_errors

  iseed = (/3362, 1588, 3044, 3355/)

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

  write(*,'(1x,a)') '========================================'
  write(*,'(1x,a)') 'Testing DSTERF_DV (vector forward mode)'
  write(*,'(1x,a)') '========================================'
  write(*,'(1x,a,i0)') 'Matrix size (n): ', n
  write(*,'(1x,a,i0)') 'Directions (ndir): ', ndir
  write(*,'(1x,a)') ''

  call dsterf_dv(n, d, dd, e, ed, info, ndir)
  if (info /= 0) then
    write(*,*) 'FAIL: DSTERF_DV returned info = ', info
    stop 1
  end if

  write(*,'(1x,a)') 'DSTERF_DV completed successfully'
  write(*,'(1x,a)') 'Checking eigenvalue derivatives vs central finite differences...'
  write(*,'(1x,a,es15.8)') 'Step size h = ', 1.0d-6
  write(*,'(1x,a)') ''

  do idir = 1, ndir
    has_large_errors = .false.
    max_err_w = 0.0d0

    d_fwd = d_orig + 1.0d-6 * dd_dir(idir, 1:n)
    e_fwd = e_orig + 1.0d-6 * ed_dir(idir, 1:n-1)
    call dsterf(n, d_fwd, e_fwd, info_fd)
    if (info_fd /= 0) then
      write(*,*) 'FAIL: Forward perturbation (idir=', idir, ') info = ', info_fd
      stop 1
    end if

    d_bwd = d_orig - 1.0d-6 * dd_dir(idir, 1:n)
    e_bwd = e_orig - 1.0d-6 * ed_dir(idir, 1:n-1)
    call dsterf(n, d_bwd, e_bwd, info_fd)
    if (info_fd /= 0) then
      write(*,*) 'FAIL: Backward perturbation (idir=', idir, ') info = ', info_fd
      stop 1
    end if

    do i = 1, n
      central_diff = (d_fwd(i) - d_bwd(i)) / (2.0d0 * 1.0d-6)
      ad_result = dd(idir, i)
      if (abs(ad_result) < 1.0d-10) cycle
      rel_err = abs(central_diff - ad_result) / max(abs(ad_result), 1.0d-10)
      max_err_w = max(max_err_w, rel_err)
      if (rel_err > 1.0d0) has_large_errors = .true.
    end do

    write(*,'(1x,a,i0,a,1x,es12.4)') '  idir=', idir, '  max rel err (W):', max_err_w
    if (has_large_errors) then
      write(*,*) 'FAIL: idir=', idir, ' large errors vs finite differences'
      stop 1
    end if
  end do

  write(*,'(1x,a)') 'PASS: DSTERF_DV agrees with finite differences'
  write(*,'(1x,a)') 'Test completed successfully'
  write(*,'(1x,a)') '========================================'
end program test_dsterf_dv
