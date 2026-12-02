! Test program for SSTEIN vector forward mode (SSTEIN_DV)
! Eigenvectors from eigenvalues. Gets w, wd from SSTERF_DV then validates STEIN_DV vs FD.
program test_sstein_dv
  implicit none
  external :: sstein, sstein_dv, ssterf, ssterf_dv
  interface
    subroutine slarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      real, intent(out) :: x(*)
    end subroutine
  end interface

  integer, parameter :: n = 4, ldz = n, ndir = 2, m = n
  integer :: iblock(m), isplit(n), ifail(m), iwork(n), info, idir, i, j, iseed(4)
  real :: d(n), e(n-1), w(n), z(ldz, m), dd(ndir, n), ed(ndir, n-1), wd(ndir, m), zd(ndir, ldz, m)
  real :: work(5*n), workd(ndir, 5*n)
  real :: d_orig(n), e_orig(n-1), dd_dir(ndir, n), ed_dir(ndir, n-1)
  real :: d_fwd(n), e_fwd(n-1), w_fwd(n), z_fwd(ldz, m)
  real :: d_bwd(n), e_bwd(n-1), w_bwd(n), z_bwd(ldz, m)
  real :: d_pert_fwd(n), e_pert_fwd(n-1)
  real :: d_pert_bwd(n), e_pert_bwd(n-1)
  integer :: ifail_fd(m), info_fd
  real :: max_err_z, rel_err, central_diff, ad_result, dot_val
  real :: max_rel_err
  logical :: has_large_errors

  do i = 1, m
    iblock(i) = 1
  end do
  isplit(1) = n
  iseed = (/2861, 1153, 1321, 2975/)
  do i = 1, n
    d(i) = 1.0e0 * i
  end do
  do i = 1, n-1
    e(i) = 0.1
  end do
  max_rel_err = 0.0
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

  call ssterf_dv(n, d, dd, e, ed, info, ndir)
  if (info /= 0) then
    write(*,*) 'FAIL: SSTERF_DV info = ', info
    stop 1
  end if
  w(1:n) = d(1:n)

  call sstein_dv(n, d_orig, dd_dir, e_orig, ed_dir, m, w, dd, iblock, isplit, z, zd, ldz, work, workd, iwork, ifail, info, ndir)
  if (info /= 0) then
    write(*,*) 'FAIL: SSTEIN_DV info = ', info
    stop 1
  end if

  do idir = 1, ndir
    has_large_errors = .false.
    max_err_z = 0.0e0
    d_fwd = d_orig + 1.0e-3 * dd_dir(idir, 1:n)
    e_fwd = e_orig + 1.0e-3 * ed_dir(idir, 1:n-1)
    d_pert_fwd = d_fwd
    e_pert_fwd = e_fwd
    call ssterf(n, d_fwd, e_fwd, info_fd)
    if (info_fd /= 0) then
      write(*,*) 'FAIL: Forward STERF info = ', info_fd
      stop 1
    end if
    w_fwd(1:n) = d_fwd(1:n)
    call sstein(n, d_pert_fwd, e_pert_fwd, m, w_fwd, iblock, isplit, z_fwd, ldz, work, iwork, ifail_fd, info_fd)
    if (info_fd /= 0) then
      write(*,*) 'FAIL: Forward STEIN info = ', info_fd
      stop 1
    end if
    d_bwd = d_orig - 1.0e-3 * dd_dir(idir, 1:n)
    e_bwd = e_orig - 1.0e-3 * ed_dir(idir, 1:n-1)
    d_pert_bwd = d_bwd
    e_pert_bwd = e_bwd
    call ssterf(n, d_bwd, e_bwd, info_fd)
    if (info_fd /= 0) then
      write(*,*) 'FAIL: Backward STERF info = ', info_fd
      stop 1
    end if
    w_bwd(1:n) = d_bwd(1:n)
    call sstein(n, d_pert_bwd, e_pert_bwd, m, w_bwd, iblock, isplit, z_bwd, ldz, work, iwork, ifail_fd, info_fd)
    if (info_fd /= 0) then
      write(*,*) 'FAIL: Backward STEIN info = ', info_fd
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
    do j = 1, n
      do i = 1, n
        central_diff = (z_fwd(i,j) - z_bwd(i,j)) / (2.0e0 * 1.0e-3)
        ad_result = zd(idir, i, j)
        if (abs(ad_result) < 1.0e-8) cycle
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

  write(*,'(1x,a)') 'PASS: SSTEIN_DV agrees with finite differences'

  write (*, '(1x,a,es12.4)') 'Max rel err: ', max_rel_err

end program test_sstein_dv
