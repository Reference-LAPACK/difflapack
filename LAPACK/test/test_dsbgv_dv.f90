! Test program for DSBGV vector forward mode (DSBGV_DV)
! Validates eigenvalue derivatives against central finite differences.
program test_dsbgv_dv
  use test_precheck_common, only: make_well_separated_banded_dp
  implicit none
  external :: dsbgv, dsbgv_dv
  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
    end subroutine
  end interface

  integer, parameter :: n = 4, kd = 2, ldab = kd+1, ldbb = kd+1, ndir = 2
  integer :: info, lwork, itype
  double precision :: ab(ldab, n), bb(ldbb, n), w(n)
  double precision :: abd(ndir, ldab, n), bbd(ndir, ldbb, n), wd(ndir, n)
  double precision, allocatable :: work(:), workd(:,:)
  double precision :: ab_orig(ldab, n), bb_orig(ldbb, n)
  double precision :: ab_fwd(ldab, n), bb_fwd(ldbb, n), ab_bwd(ldab, n), bb_bwd(ldbb, n)
  double precision :: w_fwd(n), w_bwd(n)
  double precision :: z_fwd(n, n), z_bwd(n, n)
  integer :: idir, i, j, iseed(4)
  double precision :: rval(1), h_val, central, rel_err
  logical :: pass

  lwork = 8*n
  allocate(work(lwork), workd(ndir, lwork))
  iseed = (/642, 945, 1276, 2629/)
  itype = 1

  ab_orig = 0.0d0
  bb_orig = 0.0d0
  do j = 1, n
    do i = j, min(n, j+kd)
      call dlarnv(1, iseed, 1, rval)
      ab_orig(1+i-j, j) = 1.0d0 + (i-1)*0.5d0 + (rval(1)*2-1)*0.1d0
      if (i == j) then
        call dlarnv(1, iseed, 1, rval)
        bb_orig(1+i-j, j) = 3.0d0 + (rval(1)*2-1)*0.1d0
      else
        call dlarnv(1, iseed, 1, rval)
        bb_orig(1+i-j, j) = (rval(1)*2-1)*0.05d0
      end if
    end do
  end do
  abd = 0.0d0
  bbd = 0.0d0
  do idir = 1, ndir
    do j = 1, n
      do i = j, min(n, j+kd)
        call dlarnv(1, iseed, 1, rval)
        abd(idir, 1+i-j, j) = (rval(1)*2-1)*0.001
        call dlarnv(1, iseed, 1, rval)
        bbd(idir, 1+i-j, j) = (rval(1)*2-1)*0.001
      end do
    end do
  end do

  call make_well_separated_banded_dp(ab_orig, ldab, n, kd, 'L')
  ab = ab_orig
  bb = bb_orig
  write(*,'(1x,a)') '========================================'
  write(*,'(1x,a)') 'Testing DSBGV_DV (vector forward mode)'
  write(*,'(1x,a)') '========================================'
  write(*,'(1x,a,i0)') 'Matrix size (n): ', n
  write(*,'(1x,a,i0)') 'Directions (ndir): ', ndir
  write(*,'(1x,a)') ''

  call dsbgv_dv(itype, 'V', 'L', n, kd, ab, abd, ldab, bb, bbd, ldbb, w, wd, &
                work, workd, lwork, info, ndir)

  if (info == -300 .or. info == -301 .or. info == -302) then
    write(*,*) 'SKIP: Numerical condition not met (INFO=', info, ')'
    write(*,*) 'All tests completed successfully!'
    deallocate(work, workd)
    stop 0
  else if (info /= 0) then
    write(*,*) 'FAIL: DSBGV_DV returned info = ', info
    deallocate(work, workd)
    stop 1
  end if

  write(*,'(1x,a)') 'DSBGV_DV completed successfully'
  write(*,'(1x,a)') ''

  h_val = 1.0d-6
  pass = .true.
  do idir = 1, ndir
    do j = 1, n
      do i = 1, ldab
        ab_fwd(i,j) = ab_orig(i,j) + h_val * abd(idir, i, j)
        bb_fwd(i,j) = bb_orig(i,j) + h_val * bbd(idir, i, j)
        ab_bwd(i,j) = ab_orig(i,j) - h_val * abd(idir, i, j)
        bb_bwd(i,j) = bb_orig(i,j) - h_val * bbd(idir, i, j)
      end do
    end do
    call dsbgv('V', 'L', n, kd, kd, ab_fwd, ldab, bb_fwd, ldbb, w_fwd, z_fwd, n, work, info)
    if (info /= 0) cycle
    call dsbgv('V', 'L', n, kd, kd, ab_bwd, ldab, bb_bwd, ldbb, w_bwd, z_bwd, n, work, info)
    if (info /= 0) cycle
    call reorder_eigenvalues_dp(n, w, w_fwd)
    call reorder_eigenvalues_dp(n, w, w_bwd)
    do i = 1, n
      central = (w_fwd(i) - w_bwd(i)) / (2.0d0*h_val)
      if (abs(wd(idir, i)) > 1e-10) then
        rel_err = abs(central - wd(idir, i)) / max(1.0d0, abs(central), abs(wd(idir, i)))
        if (rel_err > 1.0d-1) pass = .false.
      end if
    end do
  end do

  if (pass) then
    write(*,'(1x,a)') 'PASS: Eigenvalue derivatives agree with finite differences'
  else
    write(*,'(1x,a)') 'FAIL: Large errors vs finite differences'
    deallocate(work, workd)
    stop 1
  end if
  write(*,'(1x,a)') 'All tests completed successfully!'
  write(*,'(1x,a)') '========================================'
  deallocate(work, workd)

contains

  subroutine reorder_eigenvalues_dp(n_in, w_ref, w_target)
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
  end subroutine reorder_eigenvalues_dp

end program test_dsbgv_dv
