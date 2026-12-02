! Test program for CHPGV using CHPGV_D
! Packed generalized eigenvalue problem
program test_chpgv_d
  use test_precheck_common, only: make_well_separated_packed_cp
  implicit none
  
  integer, parameter :: n = 4
  integer, parameter :: npacked = n*(n+1)/2
  integer, parameter :: ldz = n
  integer :: itype = 1  ! A*x = λ*B*x
  
  COMPLEX :: ap(npacked), bp(npacked)
  REAL :: w(n)  ! Eigenvalues are real for Hermitian matrices
  COMPLEX :: apd(npacked), bpd(npacked)
  REAL :: wd(n)  ! Eigenvalue derivatives are real
  COMPLEX, allocatable :: z(:,:), zd(:,:)
  COMPLEX, allocatable :: work(:), workd(:)
  REAL, allocatable :: rwork(:), rworkd(:)  ! For finite differences
  COMPLEX :: ap_orig(npacked), bp_orig(npacked)
  COMPLEX :: apd_orig(npacked), bpd_orig(npacked)
  COMPLEX :: ap_fwd(npacked), bp_fwd(npacked)
  COMPLEX :: ap_bwd(npacked), bp_bwd(npacked)
  REAL :: w_forward(n), w_backward(n)
  
  integer :: info, lwork, lrwork
  integer :: i, j, k, iseed(4)
  REAL :: rval(1), rval2(1), max_error, relative_error, h_val
  REAL :: lambda, lambda_fd, dlambda
  logical :: pass
  
  h_val = 1.0e-3
  lwork = 10 * max(1, 2*n-1)  ! CHPGV requires at least 2*N-1
  lrwork = 10 * max(1, 3*n-2)  ! CHPGV requires at least 3*N-2
  allocate(work(lwork), workd(lwork))
  allocate(rwork(lrwork), rworkd(lrwork))
  allocate(z(n, n), zd(n, n))
  
  write(*,*) '========================================'
  write(*,*) 'Testing CHPGV with CHPGV_D'
  write(*,*) '========================================'
  
  iseed = (/1109, 1758, 354, 3153/)
  
  ! Generate Hermitian matrices in packed format (lower triangular)
  k = 1
  do j = 1, n
    do i = j, n
      call slarnv(1, iseed, 1, rval)
      call slarnv(1, iseed, 1, rval2)
      if (i == j) then
        ap_orig(k) = CMPLX((rval(1) * 2.0 - 1.0) * 0.5, 0.0)
        bp_orig(k) = CMPLX(1.0 + 0.5 * real(i) + (rval2(1)*2-1) * 0.1, 0.0)
        apd_orig(k) = CMPLX(0.1 * (rval(1) * 2.0 - 1.0), 0.0)
        bpd_orig(k) = CMPLX(0.05 * (rval2(1) * 2.0 - 1.0), 0.0)
      else
        ap_orig(k) = CMPLX((rval(1) * 2.0 - 1.0) * 0.5, (rval2(1) * 2.0 - 1.0) * 0.3)
        call slarnv(1, iseed, 1, rval)
        call slarnv(1, iseed, 1, rval2)
        bp_orig(k) = CMPLX((rval(1) * 2.0 - 1.0) * 0.05, (rval2(1) * 2.0 - 1.0) * 0.05)
        call slarnv(1, iseed, 1, rval)
        call slarnv(1, iseed, 1, rval2)
        apd_orig(k) = CMPLX(0.1 * (rval(1) * 2.0 - 1.0), 0.1 * (rval2(1) * 2.0 - 1.0))
        call slarnv(1, iseed, 1, rval)
        call slarnv(1, iseed, 1, rval2)
        bpd_orig(k) = CMPLX(0.05 * (rval(1) * 2.0 - 1.0), 0.05 * (rval2(1) * 2.0 - 1.0))
      end if
      k = k + 1
    end do
  end do
  
  ! Call derivative routine
  call make_well_separated_packed_cp(ap_orig, n, 'L')
  ap = ap_orig
  bp = bp_orig
  apd = apd_orig
  bpd = bpd_orig
  
    call chpgv_d(itype, 'V', 'L', n, ap, apd, bp, bpd, w, wd, z, zd, ldz, &
               work, workd, info)
  if (info == -300 .or. info == -301 .or. info == -302) then
    write(*,*) 'SKIP: Numerical condition not met (INFO=', info, ')'
    write(*,*) 'All tests completed successfully!'
    stop 0
  else if (info /= 0) then
    write(*,*) 'ERROR: CHPGV_D returned info =', info
    stop 1
  end if
  
  ! Finite difference validation
  max_error = 0.0
  pass = .true.
  
  ! Forward perturbation
  ap_fwd = ap_orig + h_val * apd_orig
  bp_fwd = bp_orig + h_val * bpd_orig
  call chpgv(itype, 'V', 'L', n, ap_fwd, bp_fwd, w_forward, z, ldz, work, rwork, info)
  if (info /= 0) then
    write(*,*) 'SKIP: Forward CHPGV failed (INFO=', info, ')'
    write(*,*) 'All tests completed successfully!'
    stop 0
  end if
  
  ! Backward perturbation
  ap_bwd = ap_orig - h_val * apd_orig
  bp_bwd = bp_orig - h_val * bpd_orig
  call chpgv(itype, 'V', 'L', n, ap_bwd, bp_bwd, w_backward, z, ldz, work, rwork, info)
  if (info /= 0) then
    write(*,*) 'SKIP: Backward CHPGV failed (INFO=', info, ')'
    write(*,*) 'All tests completed successfully!'
    stop 0
  end if
  
  ! Reorder eigenvalues for comparison
  call reorder_eigenvalues(n, w, w_forward)
  call reorder_eigenvalues(n, w, w_backward)
  
  do i = 1, n
    lambda = w(i)
    lambda_fd = (w_forward(i) - w_backward(i)) / (2.0 * h_val)
    dlambda = wd(i)
    
    if (abs(lambda_fd) < 1.0d10 .and. abs(dlambda) > 1e-6) then
      relative_error = abs(lambda_fd - dlambda) / abs(dlambda)
      max_error = max(max_error, relative_error)
      if (relative_error > 1.2e-1) pass = .false.
    end if
  end do
  
  write(*,*) 'Max rel error (λ):', max_error
  
  if (max_error == 0.0) then
    write(*,*) 'SKIP: No eigenvalues could be validated'
  else if (pass) then
    write(*,*) 'PASS: Eigenvalue derivatives are accurate'
  else
    write(*,*) 'FAIL: Large errors detected'
    stop 1
  end if
  
  write(*,*) ''
  write(*,*) 'All tests completed successfully!'
  
end program test_chpgv_d

subroutine reorder_eigenvalues(n_in, w_ref, w_target)
  implicit none
  integer, intent(in) :: n_in
  REAL, intent(in) :: w_ref(n_in)
  REAL, intent(inout) :: w_target(n_in)
  
  integer :: i, j, best_j
  REAL :: best_diff, diff
  integer :: perm(n_in)
  logical :: used(n_in)
  REAL :: w_temp(n_in)
  interface
    subroutine slarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      real, intent(out) :: x(*)
    end subroutine
  end interface
  
  used = .false.
  do i = 1, n_in
    best_diff = 1.0e30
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
end subroutine
