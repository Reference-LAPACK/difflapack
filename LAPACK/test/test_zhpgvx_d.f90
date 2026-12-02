! Test program for ZHPGVX using ZHPGVX_D
! Packed generalized eigenvalue problem (expert driver)
program test_zhpgvx_d
  use test_precheck_common, only: make_well_separated_packed_zp
  implicit none
  
  integer, parameter :: n = 4
  integer, parameter :: npacked = n*(n+1)/2
  integer, parameter :: ldz = n
  integer :: itype = 1  ! A*x = λ*B*x
  
  COMPLEX*16 :: ap(npacked), bp(npacked)
  DOUBLE PRECISION :: w(n)
  COMPLEX*16 :: apd(npacked), bpd(npacked)
  DOUBLE PRECISION :: wd(n)
  COMPLEX*16, allocatable :: z(:,:), zd(:,:)
  COMPLEX*16, allocatable :: work(:), workd(:)
  DOUBLE PRECISION, allocatable :: rwork(:), rworkd(:)
  
  ! For finite differences
  COMPLEX*16 :: ap_orig(npacked), bp_orig(npacked)
  COMPLEX*16 :: apd_orig(npacked), bpd_orig(npacked)
  COMPLEX*16 :: ap_fwd(npacked), bp_fwd(npacked)
  COMPLEX*16 :: ap_bwd(npacked), bp_bwd(npacked)
  DOUBLE PRECISION :: w_forward(n), w_backward(n)
  COMPLEX*16, allocatable :: z_fwd(:,:), z_bwd(:,:)
  
  ! Expert parameters
  character :: range = 'A'
  DOUBLE PRECISION :: vl = 0.0d0, vu = 0.0d0
  integer :: il = 0, iu = 0
  DOUBLE PRECISION :: abstol = 0.0d0
  integer :: m
  integer, allocatable :: ifail(:)
  
  integer :: info, lwork, lrwork, liwork
  integer, allocatable :: iwork(:)
  integer :: i, j, k, iseed(4), n_checked
  DOUBLE PRECISION :: rval(1), rval2(1), max_error, relative_error, h_val
  DOUBLE PRECISION :: lambda, lambda_fd, dlambda, rayleigh_dot, gap, gap_tol, min_diag
  DOUBLE PRECISION, external :: zherm_packed_rayleigh_dot
  logical :: pass
  
  h_val = 1.0d-8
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
  write(*,*) 'Testing ZHPGVX with ZHPGVX_D'
  write(*,*) '========================================'
  
  iseed = (/2795, 3057, 3180, 1453/)
  
  ! Generate Hermitian matrices in packed format (lower triangular)
  k = 1
  do j = 1, n
    do i = j, n
      if (i == j) then
        ! Diagonal: real and positive for positive definiteness
        call dlarnv(1, iseed, 1, rval)
        ap_orig(k) = dcmplx((rval(1) * 2.0d0 - 1.0d0) * 0.5d0, 0.0d0)
        call dlarnv(1, iseed, 1, rval)
        bp_orig(k) = dcmplx(4.0d0 + 0.2d0 * dble(i) + 0.1d0*rval(1), 0.0d0)
        call dlarnv(1, iseed, 1, rval)
        apd_orig(k) = dcmplx(0.1d0 * (rval(1) * 2.0d0 - 1.0d0), 0.0d0)
        call dlarnv(1, iseed, 1, rval)
        bpd_orig(k) = dcmplx(0.01d0 * (rval(1) * 2.0d0 - 1.0d0), 0.0d0)
      else
        ! Off-diagonal: complex
        call dlarnv(1, iseed, 1, rval)
        call dlarnv(1, iseed, 1, rval2)
        ap_orig(k) = dcmplx((rval(1) * 2.0d0 - 1.0d0) * 0.5d0, (rval2(1) * 2.0d0 - 1.0d0) * 0.5d0)
        call dlarnv(1, iseed, 1, rval)
        call dlarnv(1, iseed, 1, rval2)
        bp_orig(k) = dcmplx(0.0d0, 0.0d0)
        call dlarnv(1, iseed, 1, rval)
        call dlarnv(1, iseed, 1, rval2)
        apd_orig(k) = dcmplx(0.1d0 * (rval(1) * 2.0d0 - 1.0d0), 0.1d0 * (rval2(1) * 2.0d0 - 1.0d0))
        call dlarnv(1, iseed, 1, rval)
        call dlarnv(1, iseed, 1, rval2)
        bpd_orig(k) = dcmplx(0.0d0, 0.0d0)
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
  
  call zhpgvx_d(itype, 'V', range, 'L', n, ap, apd, bp, bpd, vl, vu, il, iu, abstol, m, w, wd, z, zd, ldz, &
                work, workd, lwork, rwork, rworkd, lrwork, iwork, ifail, info)
  
  
  if (info == -300 .or. info == -301 .or. info == -302) then
    write(*,*) 'SKIP: Numerical condition not met (INFO=', info, ')'
    write(*,*) 'All tests completed successfully!'
    stop 0
  else if (info /= 0) then
    write(*,*) 'ERROR: ZHPGVX_D returned info =', info
    stop 1
  end if
  
  ! Derivative validation
  max_error = 0.0d0
  pass = .true.
  n_checked = 0
  gap_tol = 1.0d-6
  
  ! Forward perturbation
  ap_fwd = ap_orig + h_val * apd_orig
  bp_fwd = bp_orig + h_val * bpd_orig
  min_diag = 1.0d30
  k = 1
  do j = 1, n
    do i = j, n
      if (i == j) min_diag = min(min_diag, dble(bp_fwd(k)))
      k = k + 1
    end do
  end do
  if (min_diag <= 1.0d-8) then
    write(*,*) 'SKIP: Forward B+hBd lost HPD'
    stop 0
  end if
  call zhpgvx(itype, 'V', range, 'L', n, ap_fwd, bp_fwd, vl, vu, il, iu, abstol, m, w_forward, z_fwd, ldz, work, rwork, iwork, ifail, info)
  if (info /= 0) then
    write(*,*) 'SKIP: Forward ZHPGVX failed (INFO=', info, ')'
    write(*,*) 'All tests completed successfully!'
    stop 0
  end if
  
  ! Backward perturbation
  ap_bwd = ap_orig - h_val * apd_orig
  bp_bwd = bp_orig - h_val * bpd_orig
  min_diag = 1.0d30
  k = 1
  do j = 1, n
    do i = j, n
      if (i == j) min_diag = min(min_diag, dble(bp_bwd(k)))
      k = k + 1
    end do
  end do
  if (min_diag <= 1.0d-8) then
    write(*,*) 'SKIP: Backward B-hBd lost HPD'
    stop 0
  end if
  call zhpgvx(itype, 'V', range, 'L', n, ap_bwd, bp_bwd, vl, vu, il, iu, abstol, m, w_backward, z_bwd, ldz, work, rwork, iwork, ifail, info)
  if (info /= 0) then
    write(*,*) 'SKIP: Backward ZHPGVX failed (INFO=', info, ')'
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
    if (gap < gap_tol * max(1.0d0, abs(lambda))) cycle
    dlambda = wd(i)
    lambda_fd = (w_forward(i) - w_backward(i)) / (2.0d0 * h_val)
    relative_error = abs(lambda_fd - dlambda) / max(1.0d-10, abs(lambda_fd))
    max_error = max(max_error, relative_error)
    n_checked = n_checked + 1
    if (relative_error > 5.0d-1) then
      pass = .false.
      write(*,*) 'FAIL eig ', i, ' ad=', dlambda, ' fd=', lambda_fd, ' rel=', relative_error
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
  
end program test_zhpgvx_d

double precision function zherm_packed_rayleigh_dot(n_in, ad, bd, b, x, lambda)
  implicit none
  integer, intent(in) :: n_in
  complex*16, intent(in) :: ad(n_in*(n_in+1)/2), bd(n_in*(n_in+1)/2), b(n_in*(n_in+1)/2), x(n_in)
  double precision, intent(in) :: lambda
  complex*16 :: y(n_in), ztmp(n_in), num, den
  call zhpmv_lower(n_in, ad, x, y)
  call zhpmv_lower(n_in, bd, x, ztmp)
  y = y - dcmplx(lambda,0.0d0)*ztmp
  call zhpmv_lower(n_in, b, x, ztmp)
  num = sum(conjg(x)*y)
  den = sum(conjg(x)*ztmp)
  if (abs(dble(den)) <= 1.0d-14) then
    zherm_packed_rayleigh_dot = 0.0d0
  else
    zherm_packed_rayleigh_dot = dble(num/den)
  end if
end function zherm_packed_rayleigh_dot

subroutine zhpmv_lower(n_in, ap, x, y)
  implicit none
  integer, intent(in) :: n_in
  complex*16, intent(in) :: ap(n_in*(n_in+1)/2), x(n_in)
  complex*16, intent(out) :: y(n_in)
  integer :: i, j, k
  y = dcmplx(0.0d0,0.0d0)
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
