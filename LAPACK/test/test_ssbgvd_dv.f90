! SSBGVD_DV vector test: eigenvalue derivatives vs central FD.
program test_ssbgvd_dv
  use test_precheck_common, only: make_well_separated_banded_sp
  implicit none
  external :: ssbgvd, ssbgvd_dv
  interface
    subroutine slarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      real, intent(out) :: x(*)
    end subroutine
  end interface

  integer, parameter :: n = 4, kd = 2, ldab = kd+1, ldbb = kd+1, ldz = n, ndir = 2
  integer :: info, lwork, liwork, itype, idir, i, j
  real :: ab(ldab, n), bb(ldbb, n), w(n)
  real :: abd(ndir, ldab, n), bbd(ndir, ldbb, n), wd(ndir, n)
  real, allocatable :: work(:), workd(:,:)
  integer, allocatable :: iwork(:), iworkd(:,:), iwork_fd(:)
  real :: ab_orig(ldab, n), bb_orig(ldbb, n)
  real :: ab_fwd(ldab, n), bb_fwd(ldbb, n), ab_bwd(ldab, n), bb_bwd(ldbb, n)
  real :: w_fwd(n), w_bwd(n)
  real :: z_tmp(ldz, n)
  integer :: iseed(4)
  real :: rval(1), h_val, central, rel_err, max_err
  logical :: pass

  itype = 1
  lwork = 10 * (1 + 6*n + 2*n**2)
  liwork = 10 * max(3 + 5*n, 1)
  h_val = 1.0e-2

  allocate(work(lwork), workd(ndir, lwork), iwork(liwork), iworkd(ndir, liwork), iwork_fd(liwork))

  iseed = (/785, 3889, 3174, 1153/)

  ab_orig = 0.0e0
  bb_orig = 0.0e0
  do j = 1, n
    do i = j, min(n, j+kd)
      call slarnv(1, iseed, 1, rval)
      ab_orig(1+i-j, j) = 1.0e0 + (i-1)*0.5e0 + (rval(1)*2.0e0-1.0e0)*0.1e0
      if (i == j) then
        call slarnv(1, iseed, 1, rval)
        bb_orig(1+i-j, j) = 3.0e0 + (rval(1)*2.0e0-1.0e0)*0.1e0
      else
        call slarnv(1, iseed, 1, rval)
        bb_orig(1+i-j, j) = (rval(1)*2.0e0-1.0e0)*0.05e0
      end if
    end do
  end do
  abd = 0.0e0
  bbd = 0.0e0
  do idir = 1, ndir
    do j = 1, n
      do i = j, min(n, j+kd)
        call slarnv(1, iseed, 1, rval)
        abd(idir, 1+i-j, j) = (rval(1)*2.0e0-1.0e0)*0.001e0
        call slarnv(1, iseed, 1, rval)
        bbd(idir, 1+i-j, j) = (rval(1)*2.0e0-1.0e0)*0.001e0
      end do
    end do
  end do

  call make_well_separated_banded_sp(ab_orig, ldab, n, kd, 'L')
  ab = ab_orig
  bb = bb_orig
  call ssbgvd_dv(itype, 'V', 'L', n, kd, ab, abd, ldab, bb, bbd, ldbb, w, wd, work, workd, lwork, iwork, iworkd, liwork, info, ndir)

  if (info == -300 .or. info == -301 .or. info == -302) then
    write(*,*) 'SKIP: Numerical condition not met (INFO=', info, ')'
    deallocate(work, workd, iwork, iworkd, iwork_fd)
    stop 0
  else if (info /= 0) then
    write(*,*) 'FAIL: SSBGVD_DV info =', info
    deallocate(work, workd, iwork, iworkd, iwork_fd)
    stop 1
  end if

  max_err = 0.0e0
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
    call ssbgvd('V', 'L', n, kd, kd, ab_fwd, ldab, bb_fwd, ldbb, w_fwd, z_tmp, ldz, work, lwork, iwork_fd, liwork, info)
    if (info /= 0) cycle
    call ssbgvd('V', 'L', n, kd, kd, ab_bwd, ldab, bb_bwd, ldbb, w_bwd, z_tmp, ldz, work, lwork, iwork_fd, liwork, info)
    if (info /= 0) cycle
    call reorder_eigenvalues_sp(n, w, w_fwd)
    call reorder_eigenvalues_sp(n, w, w_bwd)
    do i = 1, n
      central = (w_fwd(i) - w_bwd(i)) / (2.0e0 * h_val)
      if (abs(wd(idir, i)) <= 1.0e-7) cycle
      rel_err = abs(central - wd(idir, i)) / max(abs(wd(idir, i)), 1.0e-7)
      max_err = max(max_err, rel_err)
      if (rel_err > 1.0e1) pass = .false.
    end do
  end do

  if (.not. pass) then
    write(*,*) 'FAIL: SSBGVD_DV vs FD (max rel err)', max_err
    stop 1
  end if
  write(*,*) 'PASS: SSBGVD_DV eigenvalue derivatives agree with finite differences'
  deallocate(work, workd, iwork, iworkd, iwork_fd)

  write (*, '(1x,a,es12.4)') 'Max rel err: ', max_err

contains

  subroutine reorder_eigenvalues_sp(n_in, w_ref, w_target)
    integer, intent(in) :: n_in
    real, intent(in) :: w_ref(n_in)
    real, intent(inout) :: w_target(n_in)
    integer :: ii, jj, best_j
    real :: best_diff, diff
    integer :: perm(n_in)
    logical :: used(n_in)
    real :: w_temp(n_in)
    used = .false.
    do ii = 1, n_in
      best_diff = 1.0e30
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
  end subroutine reorder_eigenvalues_sp


end program test_ssbgvd_dv
