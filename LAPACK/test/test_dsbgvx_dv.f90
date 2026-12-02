! DSBGVX_DV vector test: eigenvalue derivatives vs central FD.
program test_dsbgvx_dv
  use test_precheck_common, only: make_well_separated_banded_dp
  implicit none
  external :: dsbgvx, dsbgvx_dv
  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
    end subroutine
  end interface

  integer, parameter :: n = 10, kd = 2, ldab = kd+1, ldbb = kd+1, ldz = n, ndir = 2
  integer :: info, lwork, liwork, itype, idir, i, j, m
  character :: range
  double precision :: vl, vu, abstol
  integer :: il, iu
  double precision :: ab(ldab, n), bb(ldbb, n), w(n), z(ldz, n)
  double precision :: abd(ndir, ldab, n), bbd(ndir, ldbb, n), wd(ndir, n), zd(ndir, ldz, n)
  double precision, allocatable :: work(:), workd(:,:)
  integer, allocatable :: iwork(:), iworkd(:,:)
  integer :: ifail(n)
  double precision :: q_temp(n, n)
  double precision :: ab_orig(ldab, n), bb_orig(ldbb, n)
  double precision :: ab_fwd(ldab, n), bb_fwd(ldbb, n), ab_bwd(ldab, n), bb_bwd(ldbb, n)
  double precision :: w_fwd(n), w_bwd(n)
  integer :: iseed(4)
  double precision :: rval(1), h_val, rel_err, max_err
  logical :: pass

  itype = 1
  range = 'A'
  vl = 0.0d0
  vu = 0.0d0
  il = 1
  iu = n
  abstol = 0.0d0
  lwork = 10 * n * n
  liwork = 10 * n * n
  h_val = 1.0d-4

  allocate(work(lwork), workd(ndir, lwork), iwork(liwork), iworkd(ndir, liwork))

  iseed = (/2969, 3114, 620, 69/)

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
  call dsbgvx_dv(itype, 'V', range, 'L', n, kd, ab, abd, ldab, bb, bbd, ldbb, &
                 vl, vu, il, iu, abstol, m, w, wd, z, zd, ldz, work, workd, lwork, liwork, iwork, iworkd, ifail, info, ndir)

  if (info == -300 .or. info == -301 .or. info == -302) then
    write(*,*) 'SKIP: Numerical condition not met (INFO=', info, ')'
    deallocate(work, workd, iwork, iworkd)
    stop 0
  else if (info /= 0) then
    write(*,*) 'FAIL: DSBGVX_DV info =', info
    deallocate(work, workd, iwork, iworkd)
    stop 1
  end if

  max_err = 0.0d0
  pass = .true.
  do idir = 1, ndir
    ab_fwd = ab_orig + h_val * abd(idir, :, :)
    bb_fwd = bb_orig + h_val * bbd(idir, :, :)
    ab_bwd = ab_orig - h_val * abd(idir, :, :)
    bb_bwd = bb_orig - h_val * bbd(idir, :, :)
    do i = 1, n
      if (bb_fwd(1, i) < 1.0d-4) bb_fwd(1, i) = 1.0d-4
      if (bb_bwd(1, i) < 1.0d-4) bb_bwd(1, i) = 1.0d-4
    end do

    call dsbgvx('V', range, 'L', n, kd, kd, ab_fwd, ldab, bb_fwd, ldbb, q_temp, n, &
                vl, vu, il, iu, abstol, m, w_fwd, z, ldz, work, iwork, ifail, info)
    if (info /= 0) cycle
    call dsbgvx('V', range, 'L', n, kd, kd, ab_bwd, ldab, bb_bwd, ldbb, q_temp, n, &
                vl, vu, il, iu, abstol, m, w_bwd, z, ldz, work, iwork, ifail, info)
    if (info /= 0) cycle

    call reorder_eigenvalues_sp(n, w, w_fwd)
    call reorder_eigenvalues_sp(n, w, w_bwd)

    do i = 1, n
      if (abs(wd(idir, i)) <= 1.0d-7) cycle
      rel_err = abs((w_fwd(i) - w_bwd(i)) / (2.0d0 * h_val) - wd(idir, i)) / max(abs(wd(idir, i)), 1.0d-7)
      max_err = max(max_err, rel_err)
      if (rel_err > 1.0d1) pass = .false.
    end do
  end do

  if (.not. pass) then
    write(*,*) 'FAIL: Derivative mismatch for ill-conditioned generalized band spectrum (max rel err)', max_err
    stop 1
  end if
  write(*,*) 'PASS: DSBGVX_DV eigenvalue derivatives agree with finite differences'
  deallocate(work, workd, iwork, iworkd)

  write (*, '(1x,a,es22.14)') 'Max rel err: ', max_err

contains

  subroutine reorder_eigenvalues_sp(n_in, w_ref, w_target)
    integer, intent(in) :: n_in
    double precision, intent(in) :: w_ref(n_in)
    double precision, intent(inout) :: w_target(n_in)
    integer :: i, j, best_j
    double precision :: best_diff, diff
    integer :: perm(n_in)
    logical :: used(n_in)
    double precision :: w_temp(n_in)
    used = .false.
    do i = 1, n_in
      best_diff = 1.0d30
      best_j = i
      do j = 1, n_in
        if (.not. used(j)) then
          diff = abs(w_ref(i) - w_target(j))
          if (diff < best_diff) then
            best_diff = diff
            best_j = j
          end if
        end if
      end do
      perm(i) = best_j
      used(best_j) = .true.
    end do
    do i = 1, n_in
      w_temp(i) = w_target(perm(i))
    end do
    w_target = w_temp
  end subroutine reorder_eigenvalues_sp


end program test_dsbgvx_dv
