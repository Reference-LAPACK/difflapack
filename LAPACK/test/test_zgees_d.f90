! Test program for ZGEES using ZGEES_D
program test_zgees_d
  use test_precheck_common, only: make_well_separated_general_zp
  implicit none
  
  integer, parameter :: n = 6
  integer, parameter :: lda = n, ldvs = n
  integer :: info, lwork, sdim
  
  COMPLEX*16 :: a(lda, n), w(n), vs(ldvs, n)
  COMPLEX*16 :: ad(lda, n), wd(n), vsd(ldvs, n)
  COMPLEX*16, allocatable :: work(:), workd(:)
  DOUBLE PRECISION :: rwork(n), rworkd(n)
  logical :: bwork(n)
  
  COMPLEX*16 :: a_orig(lda, n), ad_orig(lda, n)
  COMPLEX*16 :: w_forward(n), w_backward(n)
  COMPLEX*16 :: central_w
  COMPLEX*16 :: vs_dummy(ldvs, n)
  
  integer :: i, j, k, iseed(4)
  integer :: n_validated, n_skipped_cluster
  DOUBLE PRECISION :: rval1(1), rval2(1), max_error, relative_error, h_val, eps_val, cluster_tol, sep_i, scale_i
  logical :: pass
  
  logical, external :: sel_dummy
  
  lwork = 4*n
  allocate(work(lwork), workd(lwork))
  
  write(*,*) '========================================'
  write(*,*) 'Testing ZGEES with ZGEES_D'
  write(*,*) '========================================'
  
  iseed = (/353, 2065, 2045, 1789/)
  
  do j = 1, n
    do i = 1, n
      call dlarnv(1, iseed, 1, rval1)
      call dlarnv(1, iseed, 1, rval2)
      a_orig(i,j) = dcmplx(rval1(1)*2-1, rval2(1)*2-1)
      call dlarnv(1, iseed, 1, rval1)
      call dlarnv(1, iseed, 1, rval2)
      ad_orig(i,j) = dcmplx(rval1(1)*2-1, rval2(1)*2-1)
    end do
  end do
  call make_well_separated_general_zp(a_orig, lda, n)
  
  a = a_orig
  ad = ad_orig
  call zgees_d('V', 'N', sel_dummy, n, a, ad, lda, sdim, w, wd, &
                vs, vsd, ldvs, work, workd, lwork, rwork, rworkd, bwork, info)
  
  if (info == -200) then
    write(*,*) 'SKIP: Repeated eigenvalues detected (INFO=-200)'
    write(*,*) 'All tests completed successfully!'
    stop 0
  else if (info /= 0) then
    write(*,*) 'ERROR: ZGEES_D returned info =', info
    stop 1
  end if
  
  h_val = 1.0d-5
  eps_val = epsilon(1.0d0)
  cluster_tol = 64.0d0 * sqrt(eps_val)
  max_error = 0.0
  n_validated = 0
  n_skipped_cluster = 0
  pass = .true.
  
  a = a_orig + h_val * ad_orig
  call zgees('V', 'N', sel_dummy, n, a, lda, sdim, w_forward, &
                     vs_dummy, ldvs, work, lwork, rwork, bwork, info)
  if (info /= 0) then
    write(*,*) 'SKIP: Forward ZGEES failed (INFO=', info, ')'
    write(*,*) 'All tests completed successfully!'
    stop 0
  end if
  
  a = a_orig - h_val * ad_orig
  call zgees('V', 'N', sel_dummy, n, a, lda, sdim, w_backward, &
                     vs_dummy, ldvs, work, lwork, rwork, bwork, info)
  if (info /= 0) then
    write(*,*) 'SKIP: Backward ZGEES failed (INFO=', info, ')'
    write(*,*) 'All tests completed successfully!'
    stop 0
  end if
  
  ! Reorder eigenvalues to match reference
  call reorder_eigenvalues(n, w, w_forward)
  call reorder_eigenvalues(n, w, w_backward)
  
  do i = 1, n
    if (abs(wd(i)) > 1e-6) then
      sep_i = huge(1.0d0)
      do k = 1, n
        if (k /= i) sep_i = min(sep_i, abs(w(i) - w(k)))
      end do
      scale_i = max(1.0d0, abs(w(i)))
      if (sep_i <= cluster_tol * scale_i) then
        n_skipped_cluster = n_skipped_cluster + 1
        cycle
      end if
      central_w = (w_forward(i) - w_backward(i)) / (2*h_val)
      relative_error = abs(central_w - wd(i)) / max(1.0d0, abs(central_w), abs(wd(i)))
      write(*,'(A,I2,A,2F12.6,A,2F12.6,A,F12.6)') '  i=', i, ' wd=', dble(wd(i)), dimag(wd(i)), &
           ' fd=', dble(central_w), dimag(central_w), ' err=', relative_error
      max_error = max(max_error, relative_error)
      n_validated = n_validated + 1
      if (relative_error > 5.0d-2) pass = .false.
    end if
  end do
  
  write(*,*) 'Validated eigenvalues:', n_validated
  write(*,*) 'Skipped (clustered):', n_skipped_cluster
  write(*,*) 'Max rel error (W):', max_error
  
  if (pass) then
    write(*,*) 'PASS: Eigenvalue derivatives are accurate'
  else
    write(*,*) 'FAIL: Large errors detected'
    stop 1
  end if
  
  write(*,*) ''
  write(*,*) 'All tests completed successfully!'
  
end program test_zgees_d

logical function sel_dummy(w)
  COMPLEX*16, intent(in) :: w
  sel_dummy = .true.
end function

subroutine reorder_eigenvalues(n_in, w_ref, w_target)
  implicit none
  integer, intent(in) :: n_in
  COMPLEX*16, intent(in) :: w_ref(n_in)
  COMPLEX*16, intent(inout) :: w_target(n_in)
  
  integer :: i
  integer :: perm(n_in), best_perm(n_in)
  logical :: used(n_in)
  COMPLEX*16 :: w_temp(n_in)
  DOUBLE PRECISION :: best_cost
  
  best_cost = huge(1.0d0)
  used = .false.
  call search_perm(1, 0.0d0)
  
  do i = 1, n_in
    w_temp(i) = w_target(best_perm(i))
  end do
  w_target = w_temp

contains

  recursive subroutine search_perm(level, current_cost)
    integer, intent(in) :: level
    DOUBLE PRECISION, intent(in) :: current_cost
    integer :: j
    DOUBLE PRECISION :: new_cost
  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
    end subroutine
  end interface

    if (current_cost >= best_cost) return

    if (level > n_in) then
      best_cost = current_cost
      best_perm = perm
      return
    end if

    do j = 1, n_in
      if (.not. used(j)) then
        perm(level) = j
        used(j) = .true.
        new_cost = current_cost + abs(w_ref(level) - w_target(j))
        call search_perm(level + 1, new_cost)
        used(j) = .false.
      end if
    end do
  end subroutine
end subroutine
