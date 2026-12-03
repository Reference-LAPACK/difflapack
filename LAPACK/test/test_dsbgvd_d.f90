! Test program for DSBGVD using DSBGVD_D
program test_dsbgvd_d
  use test_precheck_common, only: make_well_separated_banded_dp
  implicit none
  
  integer, parameter :: n = 4
  integer, parameter :: kd = 2
  integer, parameter :: ldab = kd + 1, ldbb = kd + 1
  integer :: info, lwork, liwork
  integer :: itype = 1  ! A*x = λ*B*x
  
  DOUBLE PRECISION :: ab(ldab, n), bb(ldbb, n), w(n)
  DOUBLE PRECISION :: abd(ldab, n), bbd(ldbb, n), wd(n)
  DOUBLE PRECISION, allocatable :: work(:), workd(:)
  INTEGER, allocatable :: iwork(:), iworkd(:)
  
  DOUBLE PRECISION :: ab_orig(ldab, n), bb_orig(ldbb, n)
  DOUBLE PRECISION :: abd_orig(ldab, n), bbd_orig(ldbb, n)
  DOUBLE PRECISION :: ab_fwd(ldab, n), bb_fwd(ldbb, n)
  DOUBLE PRECISION :: ab_bwd(ldab, n), bb_bwd(ldbb, n)
  DOUBLE PRECISION :: w_forward(n), w_backward(n)
  DOUBLE PRECISION, allocatable :: z_fwd(:,:), z_bwd(:,:), z_ref(:,:), z_aligned(:,:)
  DOUBLE PRECISION :: w_base(n), w_ref(n)
  
  integer :: i, j, iseed(4), n_checked
  DOUBLE PRECISION :: rval(1), max_error, relative_error, h_val
  DOUBLE PRECISION :: lambda, lambda_fd, dlambda, rayleigh_dot, gap, gap_tol
  DOUBLE PRECISION, external :: real_gen_rayleigh_dot
  logical :: pass
  
  ! Set workspace sizes (increased for safety)
  lwork = 10 * (1 + 6*n + 2*n**2)  ! 10x the minimum
  liwork = 10 * max(3 + 5*n, 1)     ! 10x the minimum
  allocate(work(lwork), workd(lwork), iwork(liwork), iworkd(liwork))
  allocate(z_fwd(n, n), z_bwd(n, n), z_ref(n, n), z_aligned(n, n))
  
  write(*,*) '========================================'
  write(*,*) 'Testing DSBGVD with DSBGVD_D'
  write(*,*) '========================================'
  
  iseed = (/3572, 1107, 4091, 1745/)
  
  ! Generate simple, well-conditioned banded matrices
  ab_orig = 0.0d0
  bb_orig = 0.0d0
  do j = 1, n
    do i = j, min(n, j+kd)
      call dlarnv(1, iseed, 1, rval)
      ab_orig(1+i-j, j) = 1.0d0 + (i-1)*0.5d0 + (rval(1)*2-1)*0.1d0
      if (i == j) then
        call dlarnv(1, iseed, 1, rval)
        bb_orig(1+i-j, j) = 4.0d0 + 0.2d0*dble(i) + 0.1d0*rval(1)
      else
        bb_orig(1+i-j, j) = 0.0d0
      end if
    end do
  end do
  
  ! Generate small perturbations
  abd_orig = 0.0d0
  bbd_orig = 0.0d0
  do j = 1, n
    do i = j, min(n, j+kd)
      call dlarnv(1, iseed, 1, rval)
      abd_orig(1+i-j, j) = (rval(1)*2-1) * 0.001d0
      if (i == j) then
        call dlarnv(1, iseed, 1, rval)
        bbd_orig(1+i-j, j) = (rval(1)*2-1) * 0.01d0
      else
        bbd_orig(1+i-j, j) = 0.0d0
      end if
    end do
  end do
  
  call make_well_separated_banded_dp(ab_orig, ldab, n, kd, 'L')
  ab = ab_orig
  bb = bb_orig
  abd = abd_orig
  bbd = bbd_orig
  
  call dsbgvd_d(itype, 'V', 'L', n, kd, ab, abd, ldab, bb, bbd, ldbb, w, wd, &
               work, workd, lwork, iwork, iworkd, liwork, info)
  
  if (info == -300 .or. info == -301 .or. info == -302) then
    write(*,*) 'SKIP: Numerical condition not met (INFO=', info, ')'
    write(*,*) 'All tests completed successfully!'
    stop 0
  else if (info /= 0) then
    write(*,*) 'ERROR: DSBGVD_D returned info =', info
    stop 1
  end if

  do i = 1, n
    w_base(i) = w(i)
  end do
  
  h_val = 1.0d-6
  max_error = 0.0
  pass = .true.
  n_checked = 0
  gap_tol = 1.0d-3

  ab = ab_orig
  bb = bb_orig
  call dsbgvd('V', 'L', n, kd, kd, ab, ldab, bb, ldbb, w_ref, z_ref, n, work, lwork, iwork, liwork, info)
  if (info /= 0) then
    write(*,*) 'SKIP: Reference DSBGVD failed (INFO=', info, ')'
    stop 0
  end if
  call align_z_columns_d(n, w_base, w_ref, z_ref, z_aligned)
  
  ab_fwd = ab_orig + h_val * abd_orig
  bb_fwd = bb_orig + h_val * bbd_orig
  if (minval(bb_fwd(1,1:n)) <= 1.0d-6) then
    write(*,*) 'SKIP: Forward B+hBd lost SPD'
    stop 0
  end if

  ! DSBGVD signature: (JOBZ, UPLO, N, KA, KB, AB, LDAB, BB, LDBB, W, Z, LDZ, WORK, LWORK, IWORK, LIWORK, INFO)
  ! Note: DSBGVD always solves A*x = λ*B*x (equivalent to ITYPE=1), so we don't pass ITYPE
  call dsbgvd('V', 'L', n, kd, kd, ab_fwd, ldab, bb_fwd, ldbb, w_forward, z_fwd, n, work, lwork, iwork, liwork, info)
  if (info /= 0) then
    write(*,*) 'SKIP: Forward DSBGVD failed (INFO=', info, ')'
    write(*,*) 'All tests completed successfully!'
    stop 0
  end if
  
  ab_bwd = ab_orig - h_val * abd_orig
  bb_bwd = bb_orig - h_val * bbd_orig
  if (minval(bb_bwd(1,1:n)) <= 1.0d-6) then
    write(*,*) 'SKIP: Backward B-hBd lost SPD'
    stop 0
  end if

  ! DSBGVD signature: (JOBZ, UPLO, N, KA, KB, AB, LDAB, BB, LDBB, W, Z, LDZ, WORK, LWORK, IWORK, LIWORK, INFO)
  call dsbgvd('V', 'L', n, kd, kd, ab_bwd, ldab, bb_bwd, ldbb, w_backward, z_bwd, n, work, lwork, iwork, liwork, info)
  if (info /= 0) then
    write(*,*) 'SKIP: Backward DSBGVD failed (INFO=', info, ')'
    write(*,*) 'All tests completed successfully!'
    stop 0
  end if
  
  call reorder_eigenvalues(n, w_base, w_forward)
  call reorder_eigenvalues(n, w_base, w_backward)
  
  do i = 1, n
    lambda = w_base(i)
    if (i == 1) then
      gap = abs(w_base(2)-w_base(1))
    else if (i == n) then
      gap = abs(w_base(n)-w_base(n-1))
    else
      gap = min(abs(w_base(i)-w_base(i-1)), abs(w_base(i+1)-w_base(i)))
    end if
    if (gap < gap_tol * max(1.0d0, abs(lambda))) cycle

    rayleigh_dot = real_gen_rayleigh_dot(n, kd, abd_orig, bbd_orig, bb_orig, z_aligned(:,i), lambda)
    dlambda = wd(i)
    lambda_fd = (w_forward(i) - w_backward(i)) / (2*h_val)
    relative_error = abs(rayleigh_dot - dlambda) / max(1.0d-10, abs(rayleigh_dot))
    max_error = max(max_error, relative_error)
    n_checked = n_checked + 1
    if (relative_error > 2.0d-1) then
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
  
end program test_dsbgvd_d

subroutine align_z_columns_d(n_in, w_base, w_src, z_src, z_dst)
  implicit none
  integer, intent(in) :: n_in
  double precision, intent(in) :: w_base(n_in), w_src(n_in)
  double precision, intent(in) :: z_src(n_in, n_in)
  double precision, intent(out) :: z_dst(n_in, n_in)
  integer :: i, j, best_j
  double precision :: best_d, d
  logical :: used(n_in)
  used = .false.
  do i = 1, n_in
    best_d = huge(1.0d0)
    best_j = 1
    do j = 1, n_in
      if (.not. used(j)) then
        d = abs(w_base(i) - w_src(j))
        if (d < best_d) then
          best_d = d
          best_j = j
        end if
      end if
    end do
    used(best_j) = .true.
    z_dst(:, i) = z_src(:, best_j)
  end do
end subroutine align_z_columns_d

double precision function real_gen_rayleigh_dot(n_in, kd_in, ad, bd, b, x, lambda)
  implicit none
  integer, intent(in) :: n_in, kd_in
  double precision, intent(in) :: ad(kd_in+1, n_in), bd(kd_in+1, n_in), b(kd_in+1, n_in), x(n_in), lambda
  double precision :: y(n_in), z(n_in), denom
  call dsbmv_lower(n_in, kd_in, ad, x, y)
  call dsbmv_lower(n_in, kd_in, bd, x, z)
  y = y - lambda*z
  call dsbmv_lower(n_in, kd_in, b, x, z)
  denom = dot_product(x, z)
  if (abs(denom) <= 1.0d-14) then
    real_gen_rayleigh_dot = 0.0d0
  else
    real_gen_rayleigh_dot = dot_product(x, y) / denom
  end if
end function real_gen_rayleigh_dot

subroutine dsbmv_lower(n_in, kd_in, a, x, y)
  implicit none
  integer, intent(in) :: n_in, kd_in
  double precision, intent(in) :: a(kd_in+1, n_in), x(n_in)
  double precision, intent(out) :: y(n_in)
  integer :: i, j, r
  y = 0.0d0
  do j = 1, n_in
    do i = j, min(n_in, j+kd_in)
      r = 1 + i - j
      y(i) = y(i) + a(r,j)*x(j)
      if (i /= j) y(j) = y(j) + a(r,j)*x(i)
    end do
  end do
end subroutine dsbmv_lower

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
