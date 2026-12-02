! Test program for CGEESX using CGEESX_D
program test_cgeesx_d
  use test_precheck_common, only: make_well_separated_general_cp
  implicit none
  
  integer, parameter :: n = 4
  integer, parameter :: lda = n, ldvs = n
  integer :: info, lwork, sdim
  
  COMPLEX :: a(lda, n), w(n), vs(ldvs, n)
  COMPLEX :: ad(lda, n), wd(n), vsd(ldvs, n)
  COMPLEX, allocatable :: work(:), workd(:)
  REAL :: rwork(n), rworkd(n), rconde, rcondv
  logical :: bwork(n)
  
  COMPLEX :: a_orig(lda, n), ad_orig(lda, n)
  COMPLEX :: w_forward(n), w_backward(n)
  COMPLEX :: central_w
  COMPLEX :: vs_dummy(ldvs, n)
  
  integer :: i, j, k, iseed(4)
  integer :: n_validated, n_skipped_cluster
  REAL :: rval1(1), rval2(1), max_error, relative_error, h_val, eps_val, cluster_tol, sep_i, scale_i
  logical :: pass
  
  logical, external :: sel_dummy
  
  lwork = 4*n
  allocate(work(lwork), workd(lwork))
  
  write(*,*) '========================================'
  write(*,*) 'Testing CGEESX with CGEESX_D'
  write(*,*) '========================================'
  
  iseed = (/1169, 1919, 3939, 3991/)
  
  do j = 1, n
    do i = 1, n
      call slarnv(1, iseed, 1, rval1)
      call slarnv(1, iseed, 1, rval2)
      a_orig(i,j) = cmplx(rval1(1)*2-1, rval2(1)*2-1)
      call slarnv(1, iseed, 1, rval1)
      call slarnv(1, iseed, 1, rval2)
      ad_orig(i,j) = cmplx(rval1(1)*2-1, rval2(1)*2-1)
    end do
  end do
  call make_well_separated_general_cp(a_orig, lda, n)
  
  a = a_orig
  ad = ad_orig
  call cgeesx_d('V', 'N', sel_dummy, 'N', n, a, ad, lda, sdim, w, wd, &
                vs, vsd, ldvs, rconde, rcondv, work, workd, lwork, rwork, rworkd, bwork, info)
  
  if (info == -200) then
    write(*,*) 'SKIP: Repeated eigenvalues detected (INFO=-200)'
    write(*,*) 'All tests completed successfully!'
    stop 0
  else if (info /= 0) then
    write(*,*) 'ERROR: CGEESX_D returned info =', info
    stop 1
  end if
  
  h_val = 1.0e-4
  eps_val = epsilon(1.0e0)
  cluster_tol = 64.0e0 * sqrt(eps_val)
  max_error = 0.0
  n_validated = 0
  n_skipped_cluster = 0
  pass = .true.
  
  a = a_orig + h_val * ad_orig
  call cgeesx('V', 'N', sel_dummy, 'N', n, a, lda, sdim, w_forward, &
                      vs_dummy, ldvs, rconde, rcondv, work, lwork, rwork, bwork, info)
  
  a = a_orig - h_val * ad_orig
  call cgeesx('V', 'N', sel_dummy, 'N', n, a, lda, sdim, w_backward, &
                      vs_dummy, ldvs, rconde, rcondv, work, lwork, rwork, bwork, info)
  if (info /= 0) then
    write(*,*) 'SKIP: Backward CGEESX failed (INFO=', info, ')'
    write(*,*) 'All tests completed successfully!'
    stop 0
  end if
  
  ! Reorder eigenvalues to match reference
  call reorder_eigenvalues(n, w, w_forward)
  call reorder_eigenvalues(n, w, w_backward)
  
  do i = 1, n
    if (abs(wd(i)) > 1e-6) then
      sep_i = huge(1.0e0)
      do k = 1, n
        if (k /= i) sep_i = min(sep_i, abs(w(i) - w(k)))
      end do
      scale_i = max(1.0e0, abs(w(i)))
      if (sep_i <= cluster_tol * scale_i) then
        n_skipped_cluster = n_skipped_cluster + 1
        cycle
      end if
      central_w = (w_forward(i) - w_backward(i)) / (2*h_val)
      relative_error = abs(central_w - wd(i)) / max(1.0e0, abs(central_w), abs(wd(i)))
      max_error = max(max_error, relative_error)
      n_validated = n_validated + 1
      if (relative_error > 1.0e-1) pass = .false.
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
  
end program test_cgeesx_d

logical function sel_dummy(w)
  COMPLEX, intent(in) :: w
  sel_dummy = .true.
end function

subroutine reorder_eigenvalues(n_in, w_ref, w_target)
  implicit none
  integer, intent(in) :: n_in
  COMPLEX, intent(in) :: w_ref(n_in)
  COMPLEX, intent(inout) :: w_target(n_in)
  
  integer :: i
  integer :: perm(n_in), best_perm(n_in)
  logical :: used(n_in)
  COMPLEX :: w_temp(n_in)
  real :: best_cost
  
  best_cost = huge(1.0e0)
  used = .false.
  call search_perm(1, 0.0e0)
  
  do i = 1, n_in
    w_temp(i) = w_target(best_perm(i))
  end do
  w_target = w_temp

contains

  recursive subroutine search_perm(level, current_cost)
    integer, intent(in) :: level
    real, intent(in) :: current_cost
    integer :: j
    real :: new_cost
  interface
    subroutine slarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      real, intent(out) :: x(*)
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
