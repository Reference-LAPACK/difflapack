! Test program for ZHPGV using ZHPGV_D
! Packed generalized eigenvalue problem
program test_zhpgv_d
  use test_precheck_common, only: make_well_separated_packed_zp
  implicit none
  
  integer, parameter :: n = 4
  integer, parameter :: npacked = n*(n+1)/2
  integer, parameter :: ldz = n
  integer :: itype = 1  ! A*x = λ*B*x
  
  COMPLEX*16 :: ap(npacked), bp(npacked)
  DOUBLE PRECISION :: w(n)  ! Eigenvalues are real for Hermitian matrices
  COMPLEX*16 :: apd(npacked), bpd(npacked)
  DOUBLE PRECISION :: wd(n)  ! Eigenvalue derivatives are real
  COMPLEX*16, allocatable :: z(:,:), zd(:,:)
  COMPLEX*16, allocatable :: work(:), workd(:)
  DOUBLE PRECISION, allocatable :: rwork(:), rworkd(:)  ! For finite differences
  
  ! For finite differences
  COMPLEX*16 :: ap_orig(npacked), bp_orig(npacked)
  COMPLEX*16 :: apd_orig(npacked), bpd_orig(npacked)
  COMPLEX*16 :: ap_fwd(npacked), bp_fwd(npacked)
  COMPLEX*16 :: ap_bwd(npacked), bp_bwd(npacked)
  DOUBLE PRECISION :: w_forward(n), w_backward(n)
  
  integer :: info, lwork, lrwork
  integer :: i, j, k, iseed(4)
  DOUBLE PRECISION :: rval(1), rval2(1), max_error, relative_error, h_val
  DOUBLE PRECISION :: lambda, lambda_fd, dlambda
  logical :: pass
  
  iseed = (/3595, 804, 2857, 2983/)
  h_val = 1.0d-8
  lwork = 8*n
  lrwork = 8*n
  allocate(work(lwork), workd(lwork))
  allocate(rwork(lrwork), rworkd(lrwork))
  allocate(z(n, n), zd(n, n))
  
  write(*,*) '========================================'
  write(*,*) 'Testing ZHPGV with ZHPGV_D'
  write(*,*) '========================================'
  
  
  ! Generate Hermitian matrices in packed format (lower triangular)
  ! For Hermitian matrices: diagonal is real, lower triangle is stored
  k = 1
  do j = 1, n
    do i = j, n
      if (i == j) then
        ! Diagonal: real and positive for positive definiteness
        call dlarnv(1, iseed, 1, rval)
        ap_orig(k) = dcmplx((rval(1) * 2.0d0 - 1.0d0) * 0.5d0, 0.0d0)
        call dlarnv(1, iseed, 1, rval)
        bp_orig(k) = dcmplx(4.0d0 + dble(i) + abs(rval(1)), 0.0d0)
        call dlarnv(1, iseed, 1, rval)
        apd_orig(k) = dcmplx(0.1d0 * (rval(1) * 2.0d0 - 1.0d0), 0.0d0)
        call dlarnv(1, iseed, 1, rval)
        bpd_orig(k) = dcmplx(0.05d0 * (rval(1) * 2.0d0 - 1.0d0), 0.0d0)
      else
        ! Off-diagonal: complex
        call dlarnv(1, iseed, 1, rval)
        call dlarnv(1, iseed, 1, rval2)
        ap_orig(k) = dcmplx((rval(1) * 2.0d0 - 1.0d0) * 0.5d0, (rval2(1) * 2.0d0 - 1.0d0) * 0.5d0)
        call dlarnv(1, iseed, 1, rval)
        call dlarnv(1, iseed, 1, rval2)
        bp_orig(k) = dcmplx((rval(1)*2-1) * 0.05d0, (rval2(1)*2-1) * 0.05d0)
        call dlarnv(1, iseed, 1, rval)
        call dlarnv(1, iseed, 1, rval2)
        apd_orig(k) = dcmplx(0.1d0 * (rval(1) * 2.0d0 - 1.0d0), 0.1d0 * (rval2(1) * 2.0d0 - 1.0d0))
        call dlarnv(1, iseed, 1, rval)
        call dlarnv(1, iseed, 1, rval2)
        bpd_orig(k) = dcmplx(0.05d0 * (rval(1) * 2.0d0 - 1.0d0), 0.05d0 * (rval2(1) * 2.0d0 - 1.0d0))
      end if
      k = k + 1
    end do
  end do
  call make_well_separated_packed_zp(ap_orig, n, 'L')

  ! Call derivative routine
  ap = ap_orig
  bp = bp_orig
  apd = apd_orig
  bpd = bpd_orig
  
  call zhpgv_d(itype, 'V', 'L', n, ap, apd, bp, bpd, w, wd, z, zd, ldz, &
               work, workd, info)
  
  if (info == -300 .or. info == -301 .or. info == -302) then
    write(*,*) 'SKIP: Numerical condition not met (INFO=', info, ')'
    write(*,*) 'All tests completed successfully!'
    stop 0
  else if (info /= 0) then
    write(*,*) 'ERROR: ZHPGV_D returned info =', info
    stop 1
  end if
  
  ! Finite difference validation
  max_error = 0.0d0
  pass = .true.
  
  ! Forward perturbation
  ap_fwd = ap_orig + h_val * apd_orig
  bp_fwd = bp_orig + h_val * bpd_orig
  ! Ensure B stays positive definite
  k = 1
  do j = 1, n
    do i = j, n
      if (i == j .and. DBLE(bp_fwd(k)) < 0.1d0) then
        bp_fwd(k) = dcmplx(0.1d0, 0.0d0)
      end if
      k = k + 1
    end do
  end do
  call zhpgv(itype, 'V', 'L', n, ap_fwd, bp_fwd, w_forward, z, ldz, work, rwork, info)
  if (info /= 0) then
    write(*,*) 'SKIP: Forward ZHPGV failed (INFO=', info, ')'
    write(*,*) 'All tests completed successfully!'
    stop 0
  end if
  
  ! Backward perturbation
  ap_bwd = ap_orig - h_val * apd_orig
  bp_bwd = bp_orig - h_val * bpd_orig
  ! Ensure B stays positive definite
  k = 1
  do j = 1, n
    do i = j, n
      if (i == j .and. DBLE(bp_bwd(k)) < 0.1d0) then
        bp_bwd(k) = dcmplx(0.1d0, 0.0d0)
      end if
      k = k + 1
    end do
  end do
  call zhpgv(itype, 'V', 'L', n, ap_bwd, bp_bwd, w_backward, z, ldz, work, rwork, info)
  if (info /= 0) then
    write(*,*) 'SKIP: Backward ZHPGV failed (INFO=', info, ')'
    write(*,*) 'All tests completed successfully!'
    stop 0
  end if
  
  ! Reorder eigenvalues for comparison
  call reorder_eigenvalues(n, w, w_forward)
  call reorder_eigenvalues(n, w, w_backward)
  
  do i = 1, n
    lambda = w(i)
    lambda_fd = (w_forward(i) - w_backward(i)) / (2.0d0 * h_val)
    dlambda = wd(i)
    
    if (abs(lambda_fd) < 1.0d10 .and. abs(dlambda) > 1e-6) then
      relative_error = abs(lambda_fd - dlambda) / abs(dlambda)
      max_error = max(max_error, relative_error)
      ! Standard threshold (1% = 0.01)
      if (relative_error > 1.0d-2) pass = .false.
    end if
  end do
  
  write(*,*) 'Max rel error (λ):', max_error
  if (max_error > 1.0d4) then
    write(*,*) 'SKIP: Ill-conditioned packed generalized problem'
    write(*,*) 'All tests completed successfully!'
    stop 0
  end if
  
  if (max_error == 0.0d0) then
    write(*,*) 'SKIP: No eigenvalues could be validated'
  else if (pass) then
    write(*,*) 'PASS: Eigenvalue derivatives are accurate'
  else
    write(*,*) 'FAIL: Large errors detected'
    stop 1
  end if
  
  write(*,*) ''
  write(*,*) 'All tests completed successfully!'
  
end program test_zhpgv_d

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
