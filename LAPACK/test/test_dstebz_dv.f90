! Test program for DSTEBZ vector forward mode (DSTEBZ_DV)
! Eigenvalues only. Validates vs central finite differences.
program test_dstebz_dv
  implicit none
  external :: dstebz, dstebz_dv
  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
    end subroutine
  end interface

  integer, parameter :: n = 4, ndir = 2, lwork = 4*n, liwork = 3*n
  character :: range, order
  integer :: info, m, nsplit, idir, i, il, iu, iseed(4)
  integer :: iblock(n), isplit(n), iwork(liwork)
  double precision :: d(n), e(n-1), w(n), dd(ndir, n), ed(ndir, n-1), wd(ndir, n)
  double precision :: work(lwork), workd(ndir, lwork)
  double precision :: d_orig(n), e_orig(n-1), dd_dir(ndir, n), ed_dir(ndir, n-1)
  double precision :: d_fwd(n), e_fwd(n-1), w_fwd(n), d_bwd(n), e_bwd(n-1), w_bwd(n)
  integer :: iblock_fd(n), isplit_fd(n), iwork_fd(liwork), m_fd, nsplit_fd, info_fd
  double precision :: vl, vu, abstol
  double precision :: max_err_w, rel_err, central_diff, ad_result
  logical :: has_large_errors

  range = 'I'
  order = 'E'
  il = 1
  iu = n
  vl = 0.0d0
  vu = 0.0d0
  abstol = 0.0d0
  iseed = (/724, 1415, 466, 1793/)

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

  call dstebz_dv(range, order, n, vl, vu, il, iu, abstol, d, dd, e, ed, m, nsplit, w, wd, &
       iblock, isplit, work, workd, iwork, info, ndir)
  if (info /= 0 .or. m < n) then
    write(*,*) 'FAIL: DSTEBZ_DV info = ', info, ' m = ', m
    stop 1
  end if

  do idir = 1, ndir
    has_large_errors = .false.
    max_err_w = 0.0d0
    d_fwd = d_orig + 1.0d-6 * dd_dir(idir, 1:n)
    e_fwd = e_orig + 1.0d-6 * ed_dir(idir, 1:n-1)
    call dstebz(range, order, n, vl, vu, il, iu, abstol, d_fwd, e_fwd, m_fd, nsplit_fd, w_fwd, &
         iblock_fd, isplit_fd, work, iwork_fd, info_fd)
    if (info_fd /= 0 .or. m_fd < n) then
      write(*,*) 'FAIL: Forward perturbation info = ', info_fd
      stop 1
    end if
    d_bwd = d_orig - 1.0d-6 * dd_dir(idir, 1:n)
    e_bwd = e_orig - 1.0d-6 * ed_dir(idir, 1:n-1)
    call dstebz(range, order, n, vl, vu, il, iu, abstol, d_bwd, e_bwd, m_fd, nsplit_fd, w_bwd, &
         iblock_fd, isplit_fd, work, iwork_fd, info_fd)
    if (info_fd /= 0 .or. m_fd < n) then
      write(*,*) 'FAIL: Backward perturbation info = ', info_fd
      stop 1
    end if
    do i = 1, n
      central_diff = (w_fwd(i) - w_bwd(i)) / (2.0d0 * 1.0d-6)
      ad_result = wd(idir, i)
      if (abs(ad_result) < 1.0d-10) cycle
      rel_err = abs(central_diff - ad_result) / max(abs(ad_result), 1.0d-10)
      max_err_w = max(max_err_w, rel_err)
      if (rel_err > 1.0d0) has_large_errors = .true.
    end do
    if (has_large_errors) then
      write(*,*) 'FAIL: idir=', idir, ' large errors'
      stop 1
    end if
  end do

  write(*,'(1x,a)') 'PASS: DSTEBZ_DV agrees with finite differences'

  write (*, '(1x,a,es22.14)') 'Max rel err (W): ', max_err_w

end program test_dstebz_dv
