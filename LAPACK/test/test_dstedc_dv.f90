! DSTEDC vector forward: COMPZ=I; FD comparison with eigengap precheck and retry.
program test_dstedc_dv
  use test_precheck_common, only: has_tiny_eigengap_real_dp
  implicit none
  external :: dstedc, dstedc_dv
  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
    end subroutine
  end interface

  integer, parameter :: n = 4, ne = n - 1, ldz = n, ndir = 2
  integer, parameter :: n_trials = 5
  character :: compz
  integer :: info, info_fd, idir, i, j, it, lwork, liwork, iseed(4)
  double precision :: d(n), e(ne), z(ldz, n), w(n)
  double precision :: dd(ndir, n), ed(ndir, ne), zd(ndir, ldz, n)
  double precision :: d0(n), e0(ne), dd_dir(ndir, n), ed_dir(ndir, ne)
  double precision :: d_fwd(n), e_fwd(ne), z_fwd(ldz, n)
  double precision :: d_bwd(n), e_bwd(ne), z_bwd(ldz, n)
  double precision, allocatable :: work(:), work_fd(:)
  double precision, allocatable :: workd(:,:)
  integer, allocatable :: iwork(:), iwork_fd(:)
  double precision :: max_err_w, max_err_z, rel_err, central_diff, ad_result, dot_val
  double precision, parameter :: h = 1.0d-6
  double precision, parameter :: fail_tol_w = 1.0d-3
  double precision, parameter :: fail_tol_z = 1.0d-2
  logical :: found_good_matrix

  compz = 'I'
  iseed = (/3574, 761, 1949, 1339/)

  allocate(work(1), iwork(1))
  lwork = -1; liwork = -1
  call dstedc(compz, n, d, e, z, ldz, work, lwork, iwork, liwork, info)
  if (info /= 0) then
    write(*,*) 'SKIP: DSTEDC workspace query info =', info
    stop 0
  end if
  lwork = max(1, int(work(1)))
  liwork = max(1, iwork(1))
  deallocate(work, iwork)
  allocate(work(lwork), workd(ndir, lwork), iwork(liwork))
  allocate(work_fd(lwork), iwork_fd(liwork))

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

    call dstedc(compz, n, d, e, z, ldz, work_fd, lwork, iwork_fd, liwork, info_fd)
    if (info_fd /= 0) cycle
    w = d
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
  call dstedc_dv(compz, n, d, dd, e, ed, z, zd, ldz, &
                 work, workd, lwork, iwork, liwork, info, ndir)
  if (info /= 0) then
    write(*,*) 'FAIL: DSTEDC_DV returned info =', info
    stop 1
  end if

  max_err_w = 0.0d0
  max_err_z = 0.0d0
  do idir = 1, ndir
    d_fwd = d0 + h * dd_dir(idir, 1:n)
    e_fwd = e0 + h * ed_dir(idir, 1:ne)
    call dstedc(compz, n, d_fwd, e_fwd, z_fwd, ldz, work_fd, lwork, iwork_fd, liwork, info_fd)
    if (info_fd /= 0) then
      write(*,*) 'SKIP: forward perturbation info =', info_fd
      stop 0
    end if
    d_bwd = d0 - h * dd_dir(idir, 1:n)
    e_bwd = e0 - h * ed_dir(idir, 1:ne)
    call dstedc(compz, n, d_bwd, e_bwd, z_bwd, ldz, work_fd, lwork, iwork_fd, liwork, info_fd)
    if (info_fd /= 0) then
      write(*,*) 'SKIP: backward perturbation info =', info_fd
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
    do i = 1, n
      central_diff = (d_fwd(i) - d_bwd(i)) / (2.0d0 * h)
      ad_result = dd(idir, i)
      if (abs(ad_result) < 1.0d-10) cycle
      rel_err = abs(central_diff - ad_result) / max(abs(ad_result), 1.0d-15)
      max_err_w = max(max_err_w, rel_err)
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
  end do

  write(*,*) 'Max rel error (W):', max_err_w
  write(*,*) 'Max rel error (Z):', max_err_z
  if (max_err_w > fail_tol_w .or. max_err_z > fail_tol_z) then
    write(*,*) 'FAIL: errors exceed tolerance'
    stop 1
  end if
  write(*,*) 'PASS'
  deallocate(work, workd, iwork, work_fd, iwork_fd)
end program test_dstedc_dv
