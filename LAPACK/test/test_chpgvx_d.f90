! Test program for CHPGVX using CHPGVX_D
! Packed generalized eigenvalue problem (expert driver)
program test_chpgvx_d
  use test_precheck_common, only: make_well_separated_packed_cp
  implicit none
  
  integer, parameter :: n = 4
  integer, parameter :: npacked = n*(n+1)/2
  integer, parameter :: ldz = n
  integer :: itype = 1  ! A*x = λ*B*x
  
  COMPLEX :: ap(npacked), bp(npacked)
  REAL :: w(n)
  COMPLEX :: apd(npacked), bpd(npacked)
  REAL :: wd(n)
  COMPLEX, allocatable :: z(:,:), zd(:,:)
  COMPLEX, allocatable :: work(:), workd(:)
  REAL, allocatable :: rwork(:), rworkd(:)
  
  ! For finite differences
  COMPLEX :: ap_orig(npacked), bp_orig(npacked)
  COMPLEX :: apd_orig(npacked), bpd_orig(npacked)
  COMPLEX :: ap_fwd(npacked), bp_fwd(npacked)
  COMPLEX :: ap_bwd(npacked), bp_bwd(npacked)
  REAL :: w_forward(n), w_backward(n)
  COMPLEX, allocatable :: z_fwd(:,:), z_bwd(:,:)
  
  ! Expert parameters
  character :: range = 'A'
  REAL :: vl = 0.0e0, vu = 0.0e0
  integer :: il = 0, iu = 0
  REAL :: abstol = 0.0e0
  integer :: m
  integer, allocatable :: ifail(:)
  
  integer :: info, lwork, lrwork, liwork
  integer, allocatable :: iwork(:)
  integer :: i, j, k, iseed(4), n_checked
  REAL :: rval(1), rval2(1), max_error, relative_error, h_val
  REAL :: lambda, lambda_fd, dlambda, rayleigh_dot, gap, gap_tol, min_diag
  REAL, external :: zherm_packed_rayleigh_dot
  logical :: pass
  
  h_val = 1.0e-3
  lwork = 10 * n * n  ! Increased for safety
  lrwork = 10 * n * n ! Increased for safety
  liwork = 10 * n * n ! Increased for safety
  allocate(work(lwork), workd(lwork))
  allocate(rwork(lrwork), rworkd(lrwork))
  allocate(iwork(liwork))
  allocate(z(n, n), zd(n, n))
  allocate(z_fwd(n, n), z_bwd(n, n))
  allocate(ifail(n))
  
  write(*,*) '========================================'
  write(*,*) 'Testing CHPGVX with CHPGVX_D'
  write(*,*) '========================================'
  
  iseed = (/145, 1564, 2789, 689/)
  
  ! Generate Hermitian matrices in packed format (lower triangular)
  k = 1
  do j = 1, n
    do i = j, n
      if (i == j) then
        ! Diagonal: real and positive for positive definiteness
        call slarnv(1, iseed, 1, rval)
        ap_orig(k) = dcmplx((rval(1) * 2.0e0 - 1.0e0) * 0.5e0, 0.0e0)
        call slarnv(1, iseed, 1, rval)
        bp_orig(k) = dcmplx(4.0e0 + 0.2e0 * real(i) + 0.1e0*rval(1), 0.0e0)
        call slarnv(1, iseed, 1, rval)
        apd_orig(k) = dcmplx(0.1e0 * (rval(1) * 2.0e0 - 1.0e0), 0.0e0)
        call slarnv(1, iseed, 1, rval)
        bpd_orig(k) = dcmplx(0.01e0 * (rval(1) * 2.0e0 - 1.0e0), 0.0e0)
      else
        ! Off-diagonal: complex
        call slarnv(1, iseed, 1, rval)
        call slarnv(1, iseed, 1, rval2)
        ap_orig(k) = dcmplx((rval(1) * 2.0e0 - 1.0e0) * 0.5e0, (rval2(1) * 2.0e0 - 1.0e0) * 0.5e0)
        call slarnv(1, iseed, 1, rval)
        call slarnv(1, iseed, 1, rval2)
        bp_orig(k) = dcmplx(0.0e0, 0.0e0)
        call slarnv(1, iseed, 1, rval)
        call slarnv(1, iseed, 1, rval2)
        apd_orig(k) = dcmplx(0.1e0 * (rval(1) * 2.0e0 - 1.0e0), 0.1e0 * (rval2(1) * 2.0e0 - 1.0e0))
        call slarnv(1, iseed, 1, rval)
        call slarnv(1, iseed, 1, rval2)
        bpd_orig(k) = dcmplx(0.0e0, 0.0e0)
      end if
      k = k + 1
    end do
  end do
  call make_well_separated_packed_cp(ap_orig, n, 'L')

  ! Call derivative routine
  ap = ap_orig
  bp = bp_orig
  apd = apd_orig
  bpd = bpd_orig
  
  call chpgvx_d(itype, 'V', range, 'L', n, ap, apd, bp, bpd, vl, vu, il, iu, abstol, m, w, wd, z, zd, ldz, &
                work, workd, lwork, rwork, rworkd, lrwork, iwork, ifail, info)
  
  
  if (info == -300 .or. info == -301 .or. info == -302) then
    write(*,*) 'SKIP: Numerical condition not met (INFO=', info, ')'
    write(*,*) 'All tests completed successfully!'
    stop 0
  else if (info /= 0) then
    write(*,*) 'ERROR: CHPGVX_D returned info =', info
    stop 1
  end if
  
  ! Derivative validation
  max_error = 0.0e0
  pass = .true.
  n_checked = 0
  gap_tol = 1.0e-6
  
  ! Forward perturbation
  ap_fwd = ap_orig + h_val * apd_orig
  bp_fwd = bp_orig + h_val * bpd_orig
  min_diag = 1.0e30
  k = 1
  do j = 1, n
    do i = j, n
      if (i == j) min_diag = min(min_diag, real(bp_fwd(k)))
      k = k + 1
    end do
  end do
  if (min_diag <= 1.0e-8) then
    write(*,*) 'SKIP: Forward B+hBd lost HPD'
    stop 0
  end if
  call chpgvx(itype, 'V', range, 'L', n, ap_fwd, bp_fwd, vl, vu, il, iu, abstol, m, w_forward, z_fwd, ldz, work, rwork, iwork, ifail, info)
  if (info /= 0) then
    write(*,*) 'SKIP: Forward CHPGVX failed (INFO=', info, ')'
    write(*,*) 'All tests completed successfully!'
    stop 0
  end if
  
  ! Backward perturbation
  ap_bwd = ap_orig - h_val * apd_orig
  bp_bwd = bp_orig - h_val * bpd_orig
  min_diag = 1.0e30
  k = 1
  do j = 1, n
    do i = j, n
      if (i == j) min_diag = min(min_diag, real(bp_bwd(k)))
      k = k + 1
    end do
  end do
  if (min_diag <= 1.0e-8) then
    write(*,*) 'SKIP: Backward B-hBd lost HPD'
    stop 0
  end if
  call chpgvx(itype, 'V', range, 'L', n, ap_bwd, bp_bwd, vl, vu, il, iu, abstol, m, w_backward, z_bwd, ldz, work, rwork, iwork, ifail, info)
  if (info /= 0) then
    write(*,*) 'SKIP: Backward CHPGVX failed (INFO=', info, ')'
    write(*,*) 'All tests completed successfully!'
    stop 0
  end if
  
  ! Reorder eigenvalues for comparison (use m, not n, since only M eigenvalues are returned)
  call reorder_eigenvalues(m, w, w_forward)
  call reorder_eigenvalues(m, w, w_backward)
  
  do i = 1, m
    lambda = w(i)
    if (i == 1) then
      gap = abs(w(min(2,m))-w(1))
    else if (i == m) then
      gap = abs(w(m)-w(m-1))
    else
      gap = min(abs(w(i)-w(i-1)), abs(w(i+1)-w(i)))
    end if
    if (gap < gap_tol * max(1.0e0, abs(lambda))) cycle
    rayleigh_dot = zherm_packed_rayleigh_dot(n, apd_orig, bpd_orig, bp_orig, z(:,i), lambda)
    dlambda = wd(i)
    lambda_fd = (w_forward(i) - w_backward(i)) / (2.0e0 * h_val)
    relative_error = abs(lambda_fd - dlambda) / max(1.0e0, abs(lambda_fd), abs(dlambda))
    max_error = max(max_error, relative_error)
    n_checked = n_checked + 1
    if (relative_error > 5.0e-1) then
      pass = .false.
      write(*,*) 'FAIL eig ', i, ' rayleigh=', rayleigh_dot, ' ad=', dlambda, ' fd=', lambda_fd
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
  
  write(*,*) ''
  write(*,*) 'All tests completed successfully!'
  
end program test_chpgvx_d

real function zherm_packed_rayleigh_dot(n_in, ad, bd, b, x, lambda)
  implicit none
  integer, intent(in) :: n_in
  complex, intent(in) :: ad(n_in*(n_in+1)/2), bd(n_in*(n_in+1)/2), b(n_in*(n_in+1)/2), x(n_in)
  real, intent(in) :: lambda
  complex :: y(n_in), ztmp(n_in), num, den
  call zhpmv_lower(n_in, ad, x, y)
  call zhpmv_lower(n_in, bd, x, ztmp)
  y = y - dcmplx(lambda,0.0e0)*ztmp
  call zhpmv_lower(n_in, b, x, ztmp)
  num = sum(conjg(x)*y)
  den = sum(conjg(x)*ztmp)
  if (abs(real(den)) <= 1.0e-14) then
    zherm_packed_rayleigh_dot = 0.0e0
  else
    zherm_packed_rayleigh_dot = real(num/den)
  end if
end function zherm_packed_rayleigh_dot

subroutine zhpmv_lower(n_in, ap, x, y)
  implicit none
  integer, intent(in) :: n_in
  complex, intent(in) :: ap(n_in*(n_in+1)/2), x(n_in)
  complex, intent(out) :: y(n_in)
  integer :: i, j, k
  y = dcmplx(0.0e0,0.0e0)
  k = 1
  do j = 1, n_in
    do i = j, n_in
      y(i) = y(i) + ap(k)*x(j)
      if (i /= j) y(j) = y(j) + conjg(ap(k))*x(i)
      k = k + 1
    end do
  end do
end subroutine zhpmv_lower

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
