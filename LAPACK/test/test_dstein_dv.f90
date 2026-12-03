! DSTEIN vector forward: eigenvectors from eigenvalues; FD comparison with eigengap retry.
program test_dstein_dv
  use test_precheck_common, only: has_tiny_eigengap_real_dp
  implicit none
  external :: dstein, dstein_dv, dsterf, dsterf_dv
  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
    end subroutine
  end interface

  integer, parameter :: n = 4, ne = n - 1, ldz = n, ndir = 2, m = n
  integer, parameter :: n_trials = 5
  integer :: iblock(m), isplit(n), ifail(m), iwork(n), info, info_fd, idir, i, j, it, iseed(4)
  double precision :: d(n), e(ne), w(n), z(ldz, m)
  double precision :: dd(ndir, n), ed(ndir, ne), wd(ndir, m), zd(ndir, ldz, m)
  double precision :: work(5*n), workd(ndir, 5*n)
  double precision :: d0(n), e0(ne), dd_dir(ndir, n), ed_dir(ndir, ne)
  double precision :: d_fwd(n), e_fwd(ne), w_fwd(n), z_fwd(ldz, m)
  double precision :: d_bwd(n), e_bwd(ne), w_bwd(n), z_bwd(ldz, m)
  double precision :: d_pert_fwd(n), e_pert_fwd(ne)
  double precision :: d_pert_bwd(n), e_pert_bwd(ne)
  integer :: ifail_fd(m)
  double precision :: max_err_z, rel_err, central_diff, ad_result, dot_val, max_rel_err
  double precision, parameter :: h = 1.0d-6
  double precision, parameter :: fail_tol = 1.0d-2
  logical :: found_good_matrix

  do i = 1, m
    iblock(i) = 1
  end do
  isplit(1) = n
  iseed = (/3269, 3089, 772, 1547/)

  found_good_matrix = .false.
  do it = 1, n_trials
    do i = 1, n
      d(i) = dble(i)
    end do
    do i = 1, ne
      call dlarnv(1, iseed, 1, e(i))
      e(i) = (e(i) * 2.0d0 - 1.0d0) * 0.15d0
    end do
    d0 = d; e0 = e

    d_fwd = d; e_fwd = e
    call dsterf(n, d_fwd, e_fwd, info)
    if (info /= 0) cycle
    w = d_fwd
    if (.not. has_tiny_eigengap_real_dp(w, n)) then
      found_good_matrix = .true.
      exit
    end if
  end do

  if (.not. found_good_matrix) then
    write(*,*) 'SKIP: could not generate well-separated eigenvalues'
    stop 0
  end if

  do idir = 1, ndir
    do i = 1, n
      call dlarnv(1, iseed, 1, dd(idir, i))
      dd(idir, i) = (dd(idir, i) * 2.0d0 - 1.0d0) * 0.12d0
    end do
    do i = 1, ne
      call dlarnv(1, iseed, 1, ed(idir, i))
      ed(idir, i) = (ed(idir, i) * 2.0d0 - 1.0d0) * 0.1d0
    end do
  end do
  dd_dir = dd
  ed_dir = ed

  d = d0; e = e0
  call dsterf_dv(n, d, dd, e, ed, info, ndir)
  if (info /= 0) then
    write(*,*) 'FAIL: DSTERF_DV info =', info
    stop 1
  end if
  w(1:n) = d(1:n)

  call dstein_dv(n, d0, dd_dir, e0, ed_dir, m, w, dd, iblock, isplit, &
                 z, zd, ldz, work, workd, iwork, ifail, info, ndir)
  if (info /= 0) then
    write(*,*) 'FAIL: DSTEIN_DV info =', info
    stop 1
  end if

  max_rel_err = 0.0d0
  do idir = 1, ndir
    max_err_z = 0.0d0
    d_fwd = d0 + h * dd_dir(idir, 1:n)
    e_fwd = e0 + h * ed_dir(idir, 1:ne)
    d_pert_fwd = d_fwd; e_pert_fwd = e_fwd
    call dsterf(n, d_fwd, e_fwd, info_fd)
    if (info_fd /= 0) then
      write(*,*) 'SKIP: forward STERF info =', info_fd
      stop 0
    end if
    w_fwd(1:n) = d_fwd(1:n)
    call dstein(n, d_pert_fwd, e_pert_fwd, m, w_fwd, iblock, isplit, &
                z_fwd, ldz, work, iwork, ifail_fd, info_fd)
    if (info_fd /= 0) then
      write(*,*) 'SKIP: forward STEIN info =', info_fd
      stop 0
    end if

    d_bwd = d0 - h * dd_dir(idir, 1:n)
    e_bwd = e0 - h * ed_dir(idir, 1:ne)
    d_pert_bwd = d_bwd; e_pert_bwd = e_bwd
    call dsterf(n, d_bwd, e_bwd, info_fd)
    if (info_fd /= 0) then
      write(*,*) 'SKIP: backward STERF info =', info_fd
      stop 0
    end if
    w_bwd(1:n) = d_bwd(1:n)
    call dstein(n, d_pert_bwd, e_pert_bwd, m, w_bwd, iblock, isplit, &
                z_bwd, ldz, work, iwork, ifail_fd, info_fd)
    if (info_fd /= 0) then
      write(*,*) 'SKIP: backward STEIN info =', info_fd
      stop 0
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

    do j = 1, n
      do i = 1, n
        central_diff = (z_fwd(i,j) - z_bwd(i,j)) / (2.0d0 * h)
        ad_result = zd(idir, i, j)
        if (abs(ad_result) < 1.0d-10) cycle
        rel_err = abs(central_diff - ad_result) / max(abs(ad_result), 1.0d-15)
        max_err_z = max(max_err_z, rel_err)
      end do
    end do
    max_rel_err = max(max_rel_err, max_err_z)
  end do

  write (*, '(1x,a,es22.14)') 'Max rel err: ', max_rel_err
  if (max_rel_err > fail_tol) then
    write(*,*) 'FAIL: errors exceed tolerance', fail_tol
    stop 1
  end if
  write(*,'(1x,a)') 'PASS: DSTEIN_DV agrees with finite differences'
end program test_dstein_dv
