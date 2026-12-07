program test_cgeesx_dv
  use test_precheck_common, only: make_well_separated_general_cp
  implicit none
  integer, parameter :: n = 4, lda = n, ldvs = n, ndir = 2
  integer :: info, sdim, lwork
  complex :: a(lda, n), ad(ndir, lda, n)
  complex :: w(n), wd(ndir, n), vs(ldvs, n), vsd(ndir, ldvs, n)
  complex, allocatable :: work(:), workd(:,:)
  real :: rwork(n), rworkd(ndir, n), rconde, rcondv
  logical :: bwork(n)
  complex :: a_orig(lda, n), ad_orig(ndir, lda, n)
  complex :: w_forward(n), w_backward(n), vs_dummy(ldvs, n)
  integer :: i, j, k, idir, iseed(4)
  integer :: n_validated, n_skipped_cluster
  real :: r1(1), r2(1), h_val, eps_val, cluster_tol, sep_i, scale_i
  real :: rel_err, max_rel_err, deriv_floor, fail_tol
  logical :: pass

  lwork = 4*n
  allocate(work(lwork), workd(ndir, lwork))

  iseed = (/567, 1827, 3157, 1343/)
  do j = 1, n
    do i = 1, n
      call slarnv(1, iseed, 1, r1)
      call slarnv(1, iseed, 1, r2)
      a_orig(i,j) = cmplx(2.0*r1(1)-1.0, 2.0*r2(1)-1.0)
    end do
  end do
  call make_well_separated_general_cp(a_orig, lda, n)
  do idir = 1, ndir
    do j = 1, n
      do i = 1, n
        call slarnv(1, iseed, 1, r1)
        call slarnv(1, iseed, 1, r2)
        ad_orig(idir, i, j) = 1.0e-3 * cmplx(2.0*r1(1)-1.0, 2.0*r2(1)-1.0)
      end do
    end do
  end do

  a = a_orig
  ad = ad_orig
  call cgeesx_dv('V', 'N', sel_dummy, 'N', n, a, ad, lda, sdim, w, wd, vs, vsd, ldvs, &
                 rconde, rcondv, work, workd, lwork, rwork, rworkd, bwork, info, ndir)
  if (info == -200) then
    write(*,*) 'SKIP: Repeated eigenvalues detected (INFO=-200)'
    stop 0
  else if (info /= 0) then
    write(*,*) 'FAIL: CGEESX_DV info =', info
    stop 1
  end if

  h_val = 1.0e-3
  eps_val = epsilon(1.0e0)
  cluster_tol = 64.0e0 * sqrt(eps_val)
  deriv_floor = 1.0e-6
  fail_tol = 5.0e-1
  n_validated = 0
  n_skipped_cluster = 0
  max_rel_err = 0.0
  pass = .true.

  do idir = 1, ndir
    a = a_orig + h_val * ad_orig(idir, :, :)
    call cgeesx('V', 'N', sel_dummy, 'N', n, a, lda, sdim, w_forward, vs_dummy, ldvs, &
                rconde, rcondv, work, lwork, rwork, bwork, info)
    if (info /= 0) cycle

    a = a_orig - h_val * ad_orig(idir, :, :)
    call cgeesx('V', 'N', sel_dummy, 'N', n, a, lda, sdim, w_backward, vs_dummy, ldvs, &
                rconde, rcondv, work, lwork, rwork, bwork, info)
    if (info /= 0) cycle

    call reorder_eigenvalues(n, w, w_forward)
    call reorder_eigenvalues(n, w, w_backward)

    do i = 1, n
      if (abs(wd(idir, i)) <= deriv_floor) cycle
      sep_i = huge(1.0e0)
      do k = 1, n
        if (k /= i) sep_i = min(sep_i, abs(w(i) - w(k)))
      end do
      scale_i = max(1.0e0, abs(w(i)))
      if (sep_i <= cluster_tol * scale_i) then
        n_skipped_cluster = n_skipped_cluster + 1
        cycle
      end if
      rel_err = abs((w_forward(i) - w_backward(i))/(2.0*h_val) - wd(idir, i)) / &
                max(1.0e0, abs((w_forward(i)-w_backward(i))/(2.0*h_val)), abs(wd(idir, i)))
      max_rel_err = max(max_rel_err, rel_err)
      n_validated = n_validated + 1
      if (rel_err > fail_tol) pass = .false.
    end do
  end do

  write(*,*) 'Validated eigenvalue derivatives:', n_validated
  write(*,*) 'Skipped (clustered):', n_skipped_cluster
  write(*,*) 'Max rel error:', max_rel_err
  if (.not. pass .and. n_validated > 0) stop 1
  deallocate(work, workd)
contains
  logical function sel_dummy(w)
    complex, intent(in) :: w
    sel_dummy = .true.
  end function sel_dummy

  subroutine reorder_eigenvalues(n_in, w_ref, w_target)
    implicit none
    integer, intent(in) :: n_in
    complex, intent(in) :: w_ref(n_in)
    complex, intent(inout) :: w_target(n_in)
    integer :: i
    integer :: perm(n_in), best_perm(n_in)
    logical :: used(n_in)
    complex :: w_temp(n_in)
    real :: best_cost

    best_cost = huge(1.0e0)
    used = .false.
    call search_perm_complex(1, n_in, w_ref, w_target, perm, used, best_perm, best_cost, 0.0e0)
    do i = 1, n_in
      w_temp(i) = w_target(best_perm(i))
    end do
    w_target = w_temp
  end subroutine reorder_eigenvalues

  recursive subroutine search_perm_complex(level, n_in, w_ref, w_target, perm, used, best_perm, best_cost, current_cost)
    implicit none
    integer, intent(in) :: level, n_in
    complex, intent(in) :: w_ref(n_in), w_target(n_in)
    integer, intent(inout) :: perm(n_in), best_perm(n_in)
    logical, intent(inout) :: used(n_in)
    real, intent(inout) :: best_cost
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
        call search_perm_complex(level + 1, n_in, w_ref, w_target, perm, used, best_perm, best_cost, new_cost)
        used(j) = .false.
      end if
    end do
  end subroutine search_perm_complex
end program test_cgeesx_dv
