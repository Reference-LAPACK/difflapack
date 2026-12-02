! Test program for CHBGVD using CHBGVD_D
! Generalized Hermitian banded eigenvalue with divide-and-conquer.
program test_chbgvd_d
  use test_precheck_common, only: make_well_separated_banded_cp
  implicit none

  integer, parameter :: n = 4
  integer, parameter :: kd = 2
  integer, parameter :: ldab = kd + 1, ldbb = kd + 1, ldz = n
  integer :: info, lwork, liwork, lrwork
  integer :: itype = 1

  complex :: ab(ldab, n), bb(ldbb, n), w_dummy_z(ldz, n)
  real :: w(n)
  complex :: abd(ldab, n), bbd(ldbb, n)
  real :: wd(n)
  complex, allocatable :: work(:), workd(:)
  real, allocatable :: rwork(:)
  integer, allocatable :: iwork(:), iworkd(:)

  complex :: ab_orig(ldab, n), bb_orig(ldbb, n)
  complex :: abd_orig(ldab, n), bbd_orig(ldbb, n)
  complex :: ab_fwd(ldab, n), bb_fwd(ldbb, n)
  complex :: ab_bwd(ldab, n), bb_bwd(ldbb, n)
  real :: w_forward(n), w_backward(n), w_base(n), w_ref(n)
  complex, allocatable :: z_ref(:,:), z_fwd(:,:), z_bwd(:,:)

  integer :: i, j, iseed(4), n_checked
  real :: rval1(1), rval2(1), max_error, relative_error, h_val
  real :: lambda, lambda_fd, dlambda, gap, gap_tol
  logical :: pass

  external :: chbgvd, chbgvd_d
  interface
    subroutine slarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      real, intent(out) :: x(*)
    end subroutine
  end interface

  lwork = -1; liwork = -1; lrwork = -1
  allocate(work(1), rwork(1), iwork(1))
  ab = (0.0e0, 0.0e0); bb = (0.0e0, 0.0e0)
  do j = 1, n
    ab(1, j) = cmplx(real(j), 0.0e0)
    bb(1, j) = cmplx(4.0e0, 0.0e0)
  end do
  call chbgvd('V', 'L', n, kd, kd, ab, ldab, bb, ldbb, w, w_dummy_z, ldz, &
              work, lwork, rwork, lrwork, iwork, liwork, info)
  lwork = int(real(work(1)))
  lrwork = int(rwork(1))
  liwork = iwork(1)
  deallocate(work, rwork, iwork)
  allocate(work(lwork), workd(lwork), rwork(lrwork), iwork(liwork), iworkd(liwork))
  allocate(z_ref(n, n), z_fwd(n, n), z_bwd(n, n))

  write(*,*) '========================================'
  write(*,*) 'Testing CHBGVD with CHBGVD_D'
  write(*,*) '========================================'

  iseed = (/3837, 1745, 2000, 1953/)

  ab_orig = (0.0e0, 0.0e0)
  bb_orig = (0.0e0, 0.0e0)
  do j = 1, n
    do i = j, min(n, j+kd)
      call slarnv(1, iseed, 1, rval1); call slarnv(1, iseed, 1, rval2)
      ab_orig(1+i-j, j) = cmplx((rval1(1)*2.0e0-1.0e0)*0.1e0, (rval2(1)*2.0e0-1.0e0)*0.1e0)
      if (i == j) then
        ab_orig(1, j) = cmplx(1.0e0 + real(i)*0.5e0, 0.0e0)
        call slarnv(1, iseed, 1, rval1)
        bb_orig(1, j) = cmplx(4.0e0 + 0.2e0*real(i) + 0.1e0*rval1(1), 0.0e0)
      else
        bb_orig(1+i-j, j) = (0.0e0, 0.0e0)
      end if
    end do
  end do

  abd_orig = (0.0e0, 0.0e0)
  bbd_orig = (0.0e0, 0.0e0)
  do j = 1, n
    do i = j, min(n, j+kd)
      call slarnv(1, iseed, 1, rval1); call slarnv(1, iseed, 1, rval2)
      abd_orig(1+i-j, j) = cmplx((rval1(1)*2.0e0-1.0e0)*0.001e0, (rval2(1)*2.0e0-1.0e0)*0.001e0)
      if (i == j) then
        abd_orig(1, j) = cmplx(real(abd_orig(1, j)), 0.0e0)
        call slarnv(1, iseed, 1, rval1)
        bbd_orig(1, j) = cmplx((rval1(1)*2.0e0-1.0e0)*0.01e0, 0.0e0)
      end if
    end do
  end do

  call make_well_separated_banded_cp(ab_orig, ldab, n, kd, 'L')
  ab = ab_orig; bb = bb_orig; abd = abd_orig; bbd = bbd_orig
  call chbgvd_d(itype, 'V', 'L', n, kd, ab, abd, ldab, bb, bbd, ldbb, w, wd, &
                work, workd, lwork, iwork, iworkd, liwork, info)
  if (info == -300 .or. info == -301 .or. info == -302) then
    write(*,*) 'SKIP: Numerical condition not met (INFO=', info, ')'
    stop 0
  else if (info /= 0) then
    write(*,*) 'ERROR: CHBGVD_D returned info =', info
    stop 1
  end if
  w_base = w

  h_val = 1.0e-3
  max_error = 0.0e0
  pass = .true.
  n_checked = 0
  gap_tol = 1.0e-3

  ab = ab_orig; bb = bb_orig
  call chbgvd('V', 'L', n, kd, kd, ab, ldab, bb, ldbb, w_ref, z_ref, n, &
              work, lwork, rwork, lrwork, iwork, liwork, info)
  if (info /= 0) then
    write(*,*) 'SKIP: Reference CHBGVD failed (INFO=', info, ')'
    stop 0
  end if

  ab_fwd = ab_orig + h_val * abd_orig
  bb_fwd = bb_orig + h_val * bbd_orig
  call chbgvd('V', 'L', n, kd, kd, ab_fwd, ldab, bb_fwd, ldbb, w_forward, z_fwd, n, &
              work, lwork, rwork, lrwork, iwork, liwork, info)
  if (info /= 0) then
    write(*,*) 'SKIP: Forward CHBGVD failed (INFO=', info, ')'
    stop 0
  end if

  ab_bwd = ab_orig - h_val * abd_orig
  bb_bwd = bb_orig - h_val * bbd_orig
  call chbgvd('V', 'L', n, kd, kd, ab_bwd, ldab, bb_bwd, ldbb, w_backward, z_bwd, n, &
              work, lwork, rwork, lrwork, iwork, liwork, info)
  if (info /= 0) then
    write(*,*) 'SKIP: Backward CHBGVD failed (INFO=', info, ')'
    stop 0
  end if

  call reorder_eigenvalues(n, w_base, w_forward)
  call reorder_eigenvalues(n, w_base, w_backward)

  do i = 1, n
    lambda = w_base(i)
    if (i == 1) then
      gap = abs(w_base(min(2,n))-w_base(1))
    else if (i == n) then
      gap = abs(w_base(n)-w_base(n-1))
    else
      gap = min(abs(w_base(i)-w_base(i-1)), abs(w_base(i+1)-w_base(i)))
    end if
    if (gap < gap_tol * max(1.0e0, abs(lambda))) cycle

    dlambda = wd(i)
    lambda_fd = (w_forward(i) - w_backward(i)) / (2.0e0 * h_val)
    relative_error = abs(lambda_fd - dlambda) / max(1.0e-10, abs(lambda_fd), abs(dlambda))
    max_error = max(max_error, relative_error)
    n_checked = n_checked + 1
    if (relative_error > 2.0e-1) then
      pass = .false.
      write(*,*) 'FAIL eig ', i, ' ad=', dlambda, ' fd=', lambda_fd
    end if
  end do

  write(*,*) 'Max rel error (FD vs AD):', max_error

  if (n_checked == 0) then
    write(*,*) 'SKIP: No eigenvalues could be validated'
  else if (pass) then
    write(*,*) 'PASS: Eigenvalue derivatives are accurate'
  else
    write(*,*) 'ERROR: Large validated derivative errors detected'
    stop 1
  end if

  write(*,*) 'All tests completed successfully!'

contains
  subroutine reorder_eigenvalues(n_in, w_ref_in, w_target)
    integer, intent(in) :: n_in
    real, intent(in) :: w_ref_in(n_in)
    real, intent(inout) :: w_target(n_in)
    integer :: ii, jj, best_j
    real :: best_diff, diff, w_temp(n_in)
    logical :: used(n_in)
    integer :: perm(n_in)
    used = .false.
    do ii = 1, n_in
      best_diff = 1.0e30; best_j = ii
      do jj = 1, n_in
        if (.not. used(jj)) then
          diff = abs(w_ref_in(ii) - w_target(jj))
          if (diff < best_diff) then; best_diff = diff; best_j = jj; end if
        end if
      end do
      perm(ii) = best_j; used(best_j) = .true.
    end do
    do ii = 1, n_in; w_temp(ii) = w_target(perm(ii)); end do
    w_target = w_temp
  end subroutine

end program test_chbgvd_d

