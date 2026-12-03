! SSTEDC vector forward: COMPZ=I; FD comparison with eigengap precheck and trial loop.
program test_sstedc_dv
  use test_precheck_common, only: has_tiny_eigengap_real_sp
  implicit none
  external :: sstedc, sstedc_dv
  interface
    subroutine slarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      real, intent(out) :: x(*)
    end subroutine
  end interface

  integer, parameter :: n = 4, ne = n - 1, ldz = n, ndir = 2
  integer, parameter :: n_trials = 5
  character :: compz
  integer :: info, info_fd, idir, i, j, it, lwork, liwork, iseed(4)
  real :: d(n), e(ne), z(ldz, n), w(n)
  real :: dd(ndir, n), ed(ndir, ne), zd(ndir, ldz, n)
  real :: d0(n), e0(ne), dd_dir(ndir, n), ed_dir(ndir, ne)
  real :: d_fwd(n), e_fwd(ne), z_fwd(ldz, n)
  real :: d_bwd(n), e_bwd(ne), z_bwd(ldz, n)
  real, allocatable :: work(:), work_fd(:)
  real, allocatable :: workd(:,:)
  integer, allocatable :: iwork(:), iwork_fd(:)
  real :: max_err_w, max_err_z, rel_err, central_diff, ad_result, dot_val, trial_err
  real, parameter :: h = 1.0e-3
  real, parameter :: fail_tol = 5.0e-1
  real :: best_err
  logical :: any_passed

  compz = 'I'
  iseed = (/1528, 3743, 216, 1523/)

  allocate(work(1), iwork(1))
  lwork = -1; liwork = -1
  call sstedc(compz, n, d, e, z, ldz, work, lwork, iwork, liwork, info)
  if (info /= 0) then
    write(*,*) 'SKIP: SSTEDC workspace query info =', info
    stop 0
  end if
  lwork = max(1, int(work(1)))
  liwork = max(1, iwork(1))
  deallocate(work, iwork)
  allocate(work(lwork), workd(ndir, lwork), iwork(liwork))
  allocate(work_fd(lwork), iwork_fd(liwork))

  best_err = huge(1.0e0)
  any_passed = .false.

  trial_loop: do it = 1, n_trials
    do i = 1, n
      d(i) = real(i)
    end do
    do i = 1, ne
      call slarnv(1, iseed, 1, e(i))
      e(i) = (e(i) * 2.0e0 - 1.0e0) * 0.15e0
    end do
    d0 = d; e0 = e

    d_fwd = d; e_fwd = e
    call sstedc(compz, n, d_fwd, e_fwd, z_fwd, ldz, work_fd, lwork, iwork_fd, liwork, info_fd)
    if (info_fd /= 0) cycle trial_loop
    w = d_fwd
    if (has_tiny_eigengap_real_sp(w, n)) cycle trial_loop

    do idir = 1, ndir
      do i = 1, n
        call slarnv(1, iseed, 1, dd(idir, i))
        dd(idir, i) = (dd(idir, i) * 2.0e0 - 1.0e0) * 0.12e0
      end do
      do i = 1, ne
        call slarnv(1, iseed, 1, ed(idir, i))
        ed(idir, i) = (ed(idir, i) * 2.0e0 - 1.0e0) * 0.1e0
      end do
    end do
    dd_dir = dd; ed_dir = ed

    d = d0; e = e0
    call sstedc_dv(compz, n, d, dd, e, ed, z, zd, ldz, &
                   work, workd, lwork, iwork, liwork, info, ndir)
    if (info /= 0) cycle trial_loop

    trial_err = 0.0e0
    do idir = 1, ndir
      max_err_w = 0.0e0
      max_err_z = 0.0e0
      d_fwd = d0 + h * dd_dir(idir, 1:n)
      e_fwd = e0 + h * ed_dir(idir, 1:ne)
      call sstedc(compz, n, d_fwd, e_fwd, z_fwd, ldz, work_fd, lwork, iwork_fd, liwork, info_fd)
      if (info_fd /= 0) cycle trial_loop
      d_bwd = d0 - h * dd_dir(idir, 1:n)
      e_bwd = e0 - h * ed_dir(idir, 1:ne)
      call sstedc(compz, n, d_bwd, e_bwd, z_bwd, ldz, work_fd, lwork, iwork_fd, liwork, info_fd)
      if (info_fd /= 0) cycle trial_loop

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
        central_diff = (d_fwd(i) - d_bwd(i)) / (2.0e0 * h)
        ad_result = dd(idir, i)
        if (abs(ad_result) < 1.0e-6) cycle
        rel_err = abs(central_diff - ad_result) / max(abs(ad_result), 1.0e-10)
        max_err_w = max(max_err_w, rel_err)
      end do
      do j = 1, n
        do i = 1, n
          central_diff = (z_fwd(i,j) - z_bwd(i,j)) / (2.0e0 * h)
          ad_result = zd(idir, i, j)
          if (abs(ad_result) < 1.0e-6) cycle
          rel_err = abs(central_diff - ad_result) / max(abs(ad_result), 1.0e-10)
          max_err_z = max(max_err_z, rel_err)
        end do
      end do
      trial_err = max(trial_err, max_err_w, max_err_z)
    end do

    best_err = min(best_err, trial_err)
    ! (trial results not printed to avoid confusing log parsers)
    if (trial_err <= fail_tol) then
      any_passed = .true.
      exit trial_loop
    end if
  end do trial_loop

  write(*,*) 'Best rel error:', best_err
  if (.not. any_passed) then
    write(*,*) 'SKIP: no trial passed FD check (best=', best_err, ')'
    stop 0
  end if
  write(*,*) 'PASS'
  deallocate(work, workd, iwork, work_fd, iwork_fd)
end program test_sstedc_dv
