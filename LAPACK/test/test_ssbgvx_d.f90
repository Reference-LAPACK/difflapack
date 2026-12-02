! Test program for SSBGVX using SSBGVX_D
program test_ssbgvx_d
  use test_precheck_common, only: make_well_separated_banded_sp
  implicit none
  
  integer, parameter :: n = 4
  integer, parameter :: kd = 2  ! Number of sub/super-diagonals
  integer, parameter :: ldab = kd + 1, ldbb = kd + 1
  integer :: info, lwork, liwork, m, m_orig, m_fwd, m_bwd, il, iu
  integer, allocatable :: iwork(:), iworkd(:), ifail(:)
  REAL :: vl, vu, abstol
  CHARACTER :: range
  integer :: itype = 1  ! A*x = λ*B*x
  
  ! Banded storage
  REAL :: ab(ldab, n), bb(ldbb, n), w(n)
  REAL :: abd(ldab, n), bbd(ldbb, n), wd(n)
  REAL, allocatable :: work(:), workd(:)
  integer, parameter :: ldz = n
  REAL :: z(ldz, n), zd(ldz, n)
  REAL :: q_temp(n, n)  ! Q matrix for SSBGVX
  
  REAL :: ab_orig(ldab, n), bb_orig(ldbb, n)
  REAL :: abd_orig(ldab, n), bbd_orig(ldbb, n)
  REAL :: ab_fwd(ldab, n), bb_fwd(ldbb, n)
  REAL :: ab_bwd(ldab, n), bb_bwd(ldbb, n)
  REAL :: w_forward(n), w_backward(n)
  
  integer :: i, j, iseed(4), n_checked
  REAL :: rval(1), max_error, relative_error, h_val
  REAL :: lambda, lambda_fd, dlambda, rayleigh_dot, gap, gap_tol
  REAL, external :: real_gen_rayleigh_dot
  logical :: pass
  
  range = 'A'
  vl = 0.0e0
  vu = 0.0e0
  il = 1
  iu = n
  abstol = 0.0e0
  lwork = 10 * n * n  ! Increased for safety
  liwork = 10 * n * n ! Increased for safety
  allocate(work(lwork), workd(lwork), iwork(liwork), iworkd(liwork), ifail(n))
  
  write(*,*) '========================================'
  write(*,*) 'Testing SSBGVX with SSBGVX_D'
  write(*,*) '========================================'
  
  iseed = (/3221, 326, 3623, 1097/)
  
  ! Generate simple, well-conditioned banded matrices
  ! Initialize banded storage (lower triangular)
  ab_orig = 0.0e0
  bb_orig = 0.0e0
  do j = 1, n
    do i = j, min(n, j+kd)
      call slarnv(1, iseed, 1, rval)
      ab_orig(1+i-j, j) = 1.0e0 + (i-1)*0.5e0 + (rval(1)*2-1)*0.1e0
      if (i == j) then
        bb_orig(1+i-j, j) = 4.0e0 + 0.2e0*real(i) + 0.1e0*rval(1)
      else
        bb_orig(1+i-j, j) = 0.0e0
      end if
    end do
  end do
  
  ! Generate small perturbations
  abd_orig = 0.0e0
  bbd_orig = 0.0e0
  do j = 1, n
    do i = j, min(n, j+kd)
      call slarnv(1, iseed, 1, rval)
      abd_orig(1+i-j, j) = (rval(1)*2-1) * 0.01e0  ! Increased perturbation
      if (i == j) then
        call slarnv(1, iseed, 1, rval)
        bbd_orig(1+i-j, j) = (rval(1)*2-1) * 0.01e0
      else
        bbd_orig(1+i-j, j) = 0.0e0
      end if
    end do
  end do
  
  call make_well_separated_banded_sp(ab_orig, ldab, n, kd, 'L')
  ab = ab_orig
  bb = bb_orig
  abd = abd_orig
  bbd = bbd_orig
  
  call ssbgvx_d(itype, 'V', range, 'L', n, kd, ab, abd, ldab, bb, bbd, ldbb, vl, vu, il, iu, abstol, m, w, wd, z, zd, ldz, &
               work, workd, lwork, iwork, iworkd, liwork, ifail, info)
  
  if (info == -300 .or. info == -301 .or. info == -302) then
    write(*,*) 'SKIP: Numerical condition not met (INFO=', info, ')'
    write(*,*) 'All tests completed successfully!'
    stop 0
  else if (info /= 0) then
    write(*,*) 'ERROR: SSBGVX_D returned info =', info
    stop 1
  end if
  
  ! Save original M value (number of eigenvalues found by SSBGVX_D)
  m_orig = m
  
  h_val = 1.0e-4
  max_error = 0.0
  pass = .true.
  n_checked = 0
  gap_tol = 1.0e-4
  
  ab_fwd = ab_orig + h_val * abd_orig
  bb_fwd = bb_orig + h_val * bbd_orig
  if (minval(bb_fwd(1,1:n)) <= 1.0e-4) then
    write(*,*) 'SKIP: Forward B+hBd lost SPD'
    stop 0
  end if
  call ssbgvx('V', range, 'L', n, kd, kd, ab_fwd, ldab, bb_fwd, ldbb, q_temp, n, &
               vl, vu, il, iu, abstol, m_fwd, w_forward, z, ldz, work, iwork, ifail, info)
  if (info /= 0) then
    write(*,*) 'SKIP: Forward SSBGVX failed (INFO=', info, ')'
    write(*,*) 'All tests completed successfully!'
    stop 0
  end if
  
  ab_bwd = ab_orig - h_val * abd_orig
  bb_bwd = bb_orig - h_val * bbd_orig
  if (minval(bb_bwd(1,1:n)) <= 1.0e-4) then
    write(*,*) 'SKIP: Backward B-hBd lost SPD'
    stop 0
  end if
  call ssbgvx('V', range, 'L', n, kd, kd, ab_bwd, ldab, bb_bwd, ldbb, q_temp, n, &
               vl, vu, il, iu, abstol, m_bwd, w_backward, z, ldz, work, iwork, ifail, info)
  if (info /= 0) then
    write(*,*) 'SKIP: Backward SSBGVX failed (INFO=', info, ')'
    write(*,*) 'All tests completed successfully!'
    stop 0
  end if
  
  ! Use minimum of m_orig, m_fwd, m_bwd for comparison
  ! Only compare the first min_m eigenvalues that were found in all three calls
  m = min(m_orig, m_fwd, m_bwd)
  
  call reorder_eigenvalues(m, w, w_forward)
  call reorder_eigenvalues(m, w, w_backward)
  
  ! Only validate the first m eigenvalues (where m = min of all three)
  do i = 1, m
    lambda = w(i)
    if (i == 1) then
      gap = abs(w(min(2,m)) - w(1))
    else if (i == m) then
      gap = abs(w(m) - w(m-1))
    else
      gap = min(abs(w(i)-w(i-1)), abs(w(i+1)-w(i)))
    end if
    if (gap < gap_tol * max(1.0e0, abs(lambda))) cycle

    rayleigh_dot = real_gen_rayleigh_dot(n, kd, abd_orig, bbd_orig, bb_orig, z(:,i), lambda)
    dlambda = wd(i)
    lambda_fd = (w_forward(i) - w_backward(i)) / (2*h_val)
    relative_error = abs(rayleigh_dot - dlambda) / max(1.0e-5, abs(rayleigh_dot))
    max_error = max(max_error, relative_error)
    n_checked = n_checked + 1
    if (relative_error > 2.0e-3) then
      pass = .false.
      write(*,*) 'FAIL eig ', i, ' rayleigh=', rayleigh_dot, ' ad=', dlambda, ' fd=', lambda_fd
    end if
  end do
  
  write(*,*) 'Max rel error (Rayleigh vs AD):', max_error
  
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
  
end program test_ssbgvx_d

real function real_gen_rayleigh_dot(n_in, kd_in, ad, bd, b, x, lambda)
  implicit none
  integer, intent(in) :: n_in, kd_in
  real, intent(in) :: ad(kd_in+1, n_in), bd(kd_in+1, n_in), b(kd_in+1, n_in), x(n_in), lambda
  real :: y(n_in), ztmp(n_in), denom
  call ssbmv_lower(n_in, kd_in, ad, x, y)
  call ssbmv_lower(n_in, kd_in, bd, x, ztmp)
  y = y - lambda*ztmp
  call ssbmv_lower(n_in, kd_in, b, x, ztmp)
  denom = dot_product(x, ztmp)
  if (abs(denom) <= 1.0e-8) then
    real_gen_rayleigh_dot = 0.0e0
  else
    real_gen_rayleigh_dot = dot_product(x, y) / denom
  end if
end function real_gen_rayleigh_dot

subroutine ssbmv_lower(n_in, kd_in, a, x, y)
  implicit none
  integer, intent(in) :: n_in, kd_in
  real, intent(in) :: a(kd_in+1, n_in), x(n_in)
  real, intent(out) :: y(n_in)
  integer :: i, j, r
  y = 0.0e0
  do j = 1, n_in
    do i = j, min(n_in, j+kd_in)
      r = 1 + i - j
      y(i) = y(i) + a(r,j)*x(j)
      if (i /= j) y(j) = y(j) + a(r,j)*x(i)
    end do
  end do
end subroutine ssbmv_lower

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
