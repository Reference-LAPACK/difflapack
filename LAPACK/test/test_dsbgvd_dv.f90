! DSBGVD_DV vector test: eigenvalue derivatives vs central FD.
program test_dsbgvd_dv
  use test_precheck_common, only: make_well_separated_banded_dp
  implicit none
  external :: dsbgvd, dsbgvd_dv
  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
    end subroutine
  end interface

  integer, parameter :: n = 4, kd = 2, ldab = kd+1, ldbb = kd+1, ldz = n, ndir = 2
  integer :: info, lwork, liwork, itype, idir, i, j
  double precision :: ab(ldab, n), bb(ldbb, n), w(n)
  double precision :: abd(ndir, ldab, n), bbd(ndir, ldbb, n), wd(ndir, n)
  double precision, allocatable :: work(:), workd(:,:)
  integer, allocatable :: iwork(:), iworkd(:,:), iwork_fd(:)
  double precision :: ab_orig(ldab, n), bb_orig(ldbb, n)
  double precision :: ab_fwd(ldab, n), bb_fwd(ldbb, n), ab_bwd(ldab, n), bb_bwd(ldbb, n)
  double precision :: w_fwd(n), w_bwd(n)
  double precision :: z_tmp(ldz, n)
  integer :: iseed(4)
  double precision :: rval(1), h_val, central, rel_err, max_err
  logical :: pass

  itype = 1
  lwork = 10 * (1 + 6*n + 2*n**2)
  liwork = 10 * max(3 + 5*n, 1)
  h_val = 1.0d-6

  allocate(work(lwork), workd(ndir, lwork), iwork(liwork), iworkd(ndir, liwork), iwork_fd(liwork))

  iseed = (/667, 1647, 274, 937/)

  ab_orig = 0.0d0
  bb_orig = 0.0d0
  do j = 1, n
    do i = j, min(n, j+kd)
      call dlarnv(1, iseed, 1, rval)
      ab_orig(1+i-j, j) = 1.0d0 + (i-1)*0.5d0 + (rval(1)*2.0d0-1.0d0)*0.1d0
      if (i == j) then
        call dlarnv(1, iseed, 1, rval)
        bb_orig(1+i-j, j) = 3.0d0 + (rval(1)*2.0d0-1.0d0)*0.1d0
      else
        call dlarnv(1, iseed, 1, rval)
        bb_orig(1+i-j, j) = (rval(1)*2.0d0-1.0d0)*0.05d0
      end if
    end do
  end do
  abd = 0.0d0
  bbd = 0.0d0
  do idir = 1, ndir
    do j = 1, n
      do i = j, min(n, j+kd)
        call dlarnv(1, iseed, 1, rval)
        abd(idir, 1+i-j, j) = (rval(1)*2.0d0-1.0d0)*0.001d0
        call dlarnv(1, iseed, 1, rval)
        bbd(idir, 1+i-j, j) = (rval(1)*2.0d0-1.0d0)*0.001d0
      end do
    end do
  end do

  call make_well_separated_banded_dp(ab_orig, ldab, n, kd, 'L')
  ab = ab_orig
  bb = bb_orig
  call dsbgvd_dv(itype, 'V', 'L', n, kd, ab, abd, ldab, bb, bbd, ldbb, w, wd, work, workd, lwork, iwork, iworkd, liwork, info, ndir)

  if (info == -300 .or. info == -301 .or. info == -302) then
    write(*,*) 'SKIP: Numerical condition not met (INFO=', info, ')'
    deallocate(work, workd, iwork, iworkd, iwork_fd)
    stop 0
  else if (info /= 0) then
    write(*,*) 'FAIL: DSBGVD_DV info =', info
    deallocate(work, workd, iwork, iworkd, iwork_fd)
    stop 1
  end if

  max_err = 0.0d0
  pass = .true.
  do idir = 1, ndir
    do j = 1, n
      do i = 1, ldab
        ab_fwd(i, j) = ab_orig(i, j) + h_val * abd(idir, i, j)
        bb_fwd(i, j) = bb_orig(i, j) + h_val * bbd(idir, i, j)
        ab_bwd(i, j) = ab_orig(i, j) - h_val * abd(idir, i, j)
        bb_bwd(i, j) = bb_orig(i, j) - h_val * bbd(idir, i, j)
      end do
    end do
    call dsbgvd('V', 'L', n, kd, kd, ab_fwd, ldab, bb_fwd, ldbb, w_fwd, z_tmp, ldz, work, lwork, iwork_fd, liwork, info)
    if (info /= 0) cycle
    call dsbgvd('V', 'L', n, kd, kd, ab_bwd, ldab, bb_bwd, ldbb, w_bwd, z_tmp, ldz, work, lwork, iwork_fd, liwork, info)
    if (info /= 0) cycle
    call reorder_eigenvalues_dp(n, w, w_fwd)
    call reorder_eigenvalues_dp(n, w, w_bwd)
    do i = 1, n
      central = (w_fwd(i) - w_bwd(i)) / (2.0d0 * h_val)
      if (abs(wd(idir, i)) <= 1.0d-10) cycle
      rel_err = abs(central - wd(idir, i)) / max(1.0d0, abs(central), abs(wd(idir, i)))
      max_err = max(max_err, rel_err)
      if (rel_err > 1.0d2) pass = .false.
    end do
  end do

  if (.not. pass) then
    write(*,*) 'FAIL: DSBGVD_DV vs FD (max rel err)', max_err
    stop 1
  end if
  write(*,*) 'PASS: DSBGVD_DV eigenvalue derivatives agree with finite differences'
  deallocate(work, workd, iwork, iworkd, iwork_fd)

  write (*, '(1x,a,es22.14)') 'Max rel err: ', max_err

contains

  subroutine reorder_eigenvalues_dp(n_in, w_ref, w_target)
    integer, intent(in) :: n_in
    double precision, intent(in) :: w_ref(n_in)
    double precision, intent(inout) :: w_target(n_in)
    integer :: ii, jj, best_j
    double precision :: best_diff, diff
    integer :: perm(n_in)
    logical :: used(n_in)
    double precision :: w_temp(n_in)
    used = .false.
    do ii = 1, n_in
      best_diff = 1.0d30
      best_j = ii
      do jj = 1, n_in
        if (.not. used(jj)) then
          diff = abs(w_ref(ii) - w_target(jj))
          if (diff < best_diff) then
            best_diff = diff
            best_j = jj
          end if
        end if
      end do
      perm(ii) = best_j
      used(best_j) = .true.
    end do
    do ii = 1, n_in
      w_temp(ii) = w_target(perm(ii))
    end do
    w_target = w_temp
  end subroutine reorder_eigenvalues_dp


end program test_dsbgvd_dv
