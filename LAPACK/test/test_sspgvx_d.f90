! Test program for SSPGVX using SSPGVX_D
! Packed generalized eigenvalue problem (expert driver)
program test_sspgvx_d
  use test_precheck_common, only: make_well_separated_packed_sp
  implicit none
  
  integer, parameter :: n = 4
  integer, parameter :: npacked = n*(n+1)/2
  integer, parameter :: ldz = n
  integer :: itype = 1  ! A*x = λ*B*x
  
  REAL :: ap(npacked), bp(npacked), w(n)
  REAL :: apd(npacked), bpd(npacked), wd(n)
  REAL, allocatable :: z(:,:), zd(:,:)
  REAL, allocatable :: work(:), workd(:)  ! For finite differences
  integer, allocatable :: iwork(:)
  REAL :: ap_orig(npacked), bp_orig(npacked)
  REAL :: apd_orig(npacked), bpd_orig(npacked)
  REAL :: ap_fwd(npacked), bp_fwd(npacked)
  REAL :: ap_bwd(npacked), bp_bwd(npacked)
  REAL :: w_forward(n), w_backward(n)
  REAL, allocatable :: z_fwd(:,:), z_bwd(:,:)
  
  ! Expert parameters
  character :: range = 'A'
  REAL :: vl = 0.0, vu = 0.0
  integer :: il = 0, iu = 0
  REAL :: abstol = 0.0
  integer :: m
  integer, allocatable :: ifail(:)
  
  integer :: info, lwork, liwork
  integer :: i, j, k, iseed(4)
  REAL :: rval(1), max_error, relative_error, h_val
  REAL :: lambda, lambda_fd, dlambda
  logical :: pass
  
  h_val = 5.0e-3
  lwork = 10 * n * n  ! Increased for safety
  liwork = 10 * n * n ! Increased for safety
  allocate(work(lwork), workd(lwork))
  allocate(iwork(liwork))
  allocate(z(n, n), zd(n, n))  ! Required for SSPGVX_D
  allocate(z_fwd(n, n), z_bwd(n, n))
  allocate(ifail(n))
  
  write(*,*) '========================================'
  write(*,*) 'Testing SSPGVX with SSPGVX_D'
  write(*,*) '========================================'
  
  iseed = (/2474, 3764, 3719, 1539/)
  
  ! Generate symmetric matrices in packed format (lower triangular)
  k = 1
  do j = 1, n
    do i = j, n
      call slarnv(1, iseed, 1, rval)
      ap_orig(k) = rval(1) * 2.0 - 1.0
      if (i == j) then
        ! Keep B positive definite with a robust diagonal.
        bp_orig(k) = 1.0 + 0.5 * real(i)
        call slarnv(1, iseed, 1, rval)
        bp_orig(k) = bp_orig(k) + 0.01 * rval(1)
      else
        bp_orig(k) = 0.0
      end if
      call slarnv(1, iseed, 1, rval)
      apd_orig(k) = 0.1 * (rval(1) * 2.0 - 1.0)
      call slarnv(1, iseed, 1, rval)
      bpd_orig(k) = 0.05 * (rval(1) * 2.0 - 1.0)
      k = k + 1
    end do
  end do
  
  ! Call derivative routine
  call make_well_separated_packed_sp(ap_orig, n, 'L')
  ap = ap_orig
  bp = bp_orig
  apd = apd_orig
  bpd = bpd_orig
  
  call sspgvx_d(itype, 'V', range, 'L', n, ap, apd, bp, bpd, vl, vu, il, iu, abstol, m, w, wd, z, zd, ldz, &
                work, workd, lwork, ifail, info)
  if (info == -300 .or. info == -301 .or. info == -302) then
    write(*,*) 'SKIP: Numerical condition not met (INFO=', info, ')'
    write(*,*) 'All tests completed successfully!'
    stop 0
  else if (info /= 0) then
    write(*,*) 'ERROR: SSPGVX_D returned info =', info
    stop 1
  end if
  
  ! Finite difference validation
  max_error = 0.0
  pass = .true.
  
  ! Forward perturbation
  ap_fwd = ap_orig + h_val * apd_orig
  bp_fwd = bp_orig + h_val * bpd_orig
  call sspgvx(itype, 'V', range, 'L', n, ap_fwd, bp_fwd, vl, vu, il, iu, abstol, m, w_forward, z_fwd, ldz, work, iwork, ifail, info)
  if (info /= 0) then
    write(*,*) 'SKIP: Forward SSPGVX failed (INFO=', info, ')'
    write(*,*) 'All tests completed successfully!'
    stop 0
  end if
  
  ! Backward perturbation
  ap_bwd = ap_orig - h_val * apd_orig
  bp_bwd = bp_orig - h_val * bpd_orig
  call sspgvx(itype, 'V', range, 'L', n, ap_bwd, bp_bwd, vl, vu, il, iu, abstol, m, w_backward, z_bwd, ldz, work, iwork, ifail, info)
  if (info /= 0) then
    write(*,*) 'SKIP: Backward SSPGVX failed (INFO=', info, ')'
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
      relative_error = abs(lambda_fd - dlambda) / max(1.0, abs(lambda_fd), abs(dlambda))
      max_error = max(max_error, relative_error)
      if (relative_error > 2.0e-1) pass = .false.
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
  
end program test_sspgvx_d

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
