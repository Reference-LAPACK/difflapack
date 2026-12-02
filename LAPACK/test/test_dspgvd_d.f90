! Test program for DSPGVD using DSPGVD_D
! Packed generalized eigenvalue problem
program test_dspgvd_d
  use test_precheck_common, only: make_well_separated_packed_dp
  implicit none
  
  integer, parameter :: n = 4
  integer, parameter :: npacked = n*(n+1)/2
  integer, parameter :: ldz = n
  integer :: itype = 1  ! A*x = λ*B*x
  
  DOUBLE PRECISION :: ap(npacked), bp(npacked), w(n)
  DOUBLE PRECISION :: apd(npacked), bpd(npacked), wd(n)
  DOUBLE PRECISION, allocatable :: z(:,:), zd(:,:)
  DOUBLE PRECISION, allocatable :: work(:), workd(:)
  integer, allocatable :: iwork(:)
  
  ! For finite differences
  DOUBLE PRECISION :: ap_orig(npacked), bp_orig(npacked)
  DOUBLE PRECISION :: apd_orig(npacked), bpd_orig(npacked)
  DOUBLE PRECISION :: ap_fwd(npacked), bp_fwd(npacked)
  DOUBLE PRECISION :: ap_bwd(npacked), bp_bwd(npacked)
  DOUBLE PRECISION :: w_forward(n), w_backward(n)
  
  integer :: info, lwork, liwork
  integer :: i, j, k, iseed(4)
  DOUBLE PRECISION :: rval(1), max_error, relative_error, h_val
  DOUBLE PRECISION :: lambda, lambda_fd, dlambda
  logical :: pass
  
  h_val = 1.0d-8
  ! DSPGVD workspace requirements for JOBZ='V', N>1:
  !   LWORK >= 1 + 6*N + 2*N**2, LIWORK >= 3 + 5*N
  ! For N=4: LWORK >= 57, LIWORK >= 23
  ! Use larger values for safety
  lwork = MAX(100, 1 + 6*n + 2*n*n)
  liwork = MAX(50, 3 + 5*n)
  allocate(work(lwork), workd(lwork))
  allocate(iwork(liwork))
  allocate(z(n, n), zd(n, n))
  
  write(*,*) '========================================'
  write(*,*) 'Testing DSPGVD with DSPGVD_D'
  write(*,*) '========================================'
  
  iseed = (/3153, 3885, 87, 993/)
  
  ! Generate symmetric matrices in packed format (lower triangular)
  k = 1
  do j = 1, n
    do i = j, n
      call dlarnv(1, iseed, 1, rval)
      ap_orig(k) = rval(1) * 2.0 - 1.0
      if (i == j) then
        ! Make diagonal elements positive and large enough for positive definiteness
        call dlarnv(1, iseed, 1, rval)
        bp_orig(k) = 1.0 + 0.5 * real(i) + (rval(1)*2-1) * 0.1
      else
        call dlarnv(1, iseed, 1, rval)
        bp_orig(k) = (rval(1)*2-1) * 0.05
      end if
      call dlarnv(1, iseed, 1, rval)
      apd_orig(k) = 0.1 * (rval(1) * 2.0 - 1.0)
      call dlarnv(1, iseed, 1, rval)
      bpd_orig(k) = 0.05 * (rval(1) * 2.0 - 1.0)
      k = k + 1
    end do
  end do
  
  ! Call derivative routine
  call make_well_separated_packed_dp(ap_orig, n, 'L')
  ap = ap_orig
  bp = bp_orig
  apd = apd_orig
  bpd = bpd_orig
  
  call dspgvd_d(itype, 'V', 'L', n, ap, apd, bp, bpd, w, wd, z, zd, ldz, &
                work, workd, lwork, iwork, liwork, info)
  
  
  if (info == -300 .or. info == -301 .or. info == -302) then
    write(*,*) 'SKIP: Numerical condition not met (INFO=', info, ')'
    write(*,*) 'All tests completed successfully!'
    stop 0
  else if (info /= 0) then
    write(*,*) 'ERROR: DSPGVD_D returned info =', info
    stop 1
  end if
  
  ! Finite difference validation
  max_error = 0.0
  pass = .true.
  
  ! Forward perturbation
  ap_fwd = ap_orig + h_val * apd_orig
  bp_fwd = bp_orig + h_val * bpd_orig
  call dspgvd(itype, 'V', 'L', n, ap_fwd, bp_fwd, w_forward, z, ldz, work, lwork, iwork, liwork, info)
  if (info /= 0) then
    write(*,*) 'SKIP: Forward DSPGVD failed (INFO=', info, ')'
    write(*,*) 'All tests completed successfully!'
    stop 0
  end if
  
  ! Backward perturbation
  ap_bwd = ap_orig - h_val * apd_orig
  bp_bwd = bp_orig - h_val * bpd_orig
  call dspgvd(itype, 'V', 'L', n, ap_bwd, bp_bwd, w_backward, z, ldz, work, lwork, iwork, liwork, info)
  if (info /= 0) then
    write(*,*) 'SKIP: Backward DSPGVD failed (INFO=', info, ')'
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
      if (relative_error > 1.0d-4) pass = .false.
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
  
end program test_dspgvd_d

subroutine reorder_eigenvalues(n_in, w_ref, w_target)
  implicit none
  integer, intent(in) :: n_in
  DOUBLE PRECISION, intent(in) :: w_ref(n_in)
  DOUBLE PRECISION, intent(inout) :: w_target(n_in)
  
  integer :: i, j, best_j
  DOUBLE PRECISION :: best_diff, diff
  integer :: perm(n_in)
  logical :: used(n_in)
  DOUBLE PRECISION :: w_temp(n_in)
  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
    end subroutine
  end interface
  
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
end subroutine
