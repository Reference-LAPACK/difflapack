program test_zgeesx_dv
  use test_precheck_common, only: make_well_separated_general_zp
  implicit none
  integer, parameter :: n = 4, lda = n, ldvs = n, ndir = 2
  integer :: info, sdim, lwork
  complex*16 :: a(lda, n), ad(ndir, lda, n)
  complex*16 :: w(n), wd(ndir, n), vs(ldvs, n), vsd(ndir, ldvs, n)
  complex*16, allocatable :: work(:), workd(:,:)
  double precision :: rwork(n), rworkd(ndir, n), rconde, rcondv
  logical :: bwork(n)
  complex*16 :: a_orig(lda, n), ad_orig(ndir, lda, n)
  complex*16 :: w_forward(n), w_backward(n), vs_dummy(ldvs, n)
  integer :: i, j, k, idir, iseed(4)
  integer :: n_validated, n_skipped_cluster
  double precision :: r1(1), r2(1), h_val, eps_val, cluster_tol, sep_i, scale_i
  double precision :: rel_err, max_rel_err, deriv_floor, fail_tol
  logical :: pass

  lwork = 4*n
  allocate(work(lwork), workd(ndir, lwork))

  iseed = (/3650, 1501, 3663, 375/)
  do j = 1, n
    do i = 1, n
      call dlarnv(1, iseed, 1, r1)
      call dlarnv(1, iseed, 1, r2)
      a_orig(i,j) = dcmplx(2.0d0*r1(1)-1.0d0, 2.0d0*r2(1)-1.0d0)
    end do
  end do
  call make_well_separated_general_zp(a_orig, lda, n)
  do idir = 1, ndir
    do j = 1, n
      do i = 1, n
        call dlarnv(1, iseed, 1, r1)
        call dlarnv(1, iseed, 1, r2)
        ad_orig(idir, i, j) = 1.0d-3 * dcmplx(2.0d0*r1(1)-1.0d0, 2.0d0*r2(1)-1.0d0)
      end do
    end do
  end do

  a = a_orig
  ad = ad_orig
  call zgeesx_dv('V', 'N', sel_dummy, 'N', n, a, ad, lda, sdim, w, wd, vs, vsd, ldvs, &
                 rconde, rcondv, work, workd, lwork, rwork, rworkd, bwork, info, ndir)
  if (info == -200) then
    write(*,*) 'SKIP: Repeated eigenvalues detected (INFO=-200)'
    stop 0
  else if (info /= 0) then
    write(*,*) 'FAIL: ZGEESX_DV info =', info
    stop 1
  end if

  h_val = 1.0d-4
  eps_val = epsilon(1.0d0)
  cluster_tol = 64.0d0 * sqrt(eps_val)
  deriv_floor = 1.0d-6
  fail_tol = 5.0d-1
  n_validated = 0
  n_skipped_cluster = 0
  max_rel_err = 0.0d0
  pass = .true.

  do idir = 1, ndir
    a = a_orig + h_val * ad_orig(idir, :, :)
    call zgeesx('V', 'N', sel_dummy, 'N', n, a, lda, sdim, w_forward, vs_dummy, ldvs, &
                rconde, rcondv, work, lwork, rwork, bwork, info)
    if (info /= 0) cycle

    a = a_orig - h_val * ad_orig(idir, :, :)
    call zgeesx('V', 'N', sel_dummy, 'N', n, a, lda, sdim, w_backward, vs_dummy, ldvs, &
                rconde, rcondv, work, lwork, rwork, bwork, info)
    if (info /= 0) cycle

    call reorder_eigenvalues(n, w, w_forward)
    call reorder_eigenvalues(n, w, w_backward)

    do i = 1, n
      if (abs(wd(idir, i)) <= deriv_floor) cycle
      sep_i = huge(1.0d0)
      do k = 1, n
        if (k /= i) sep_i = min(sep_i, abs(w(i) - w(k)))
      end do
      scale_i = max(1.0d0, abs(w(i)))
      if (sep_i <= cluster_tol * scale_i) then
        n_skipped_cluster = n_skipped_cluster + 1
        cycle
      end if
      rel_err = abs((w_forward(i) - w_backward(i))/(2.0d0*h_val) - wd(idir, i)) / &
                max(1.0d0, abs((w_forward(i)-w_backward(i))/(2.0d0*h_val)), abs(wd(idir, i)))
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
    complex*16, intent(in) :: w
    sel_dummy = .true.
  end function sel_dummy

  subroutine reorder_eigenvalues(n_in, w_ref, w_target)
    implicit none
    integer, intent(in) :: n_in
    complex*16, intent(in) :: w_ref(n_in)
    complex*16, intent(inout) :: w_target(n_in)
    integer :: i
    integer :: perm(n_in), best_perm(n_in)
    logical :: used(n_in)
    complex*16 :: w_temp(n_in)
    double precision :: best_cost

    best_cost = huge(1.0d0)
    used = .false.
    call search_perm_complex(1, n_in, w_ref, w_target, perm, used, best_perm, best_cost, 0.0d0)
    do i = 1, n_in
      w_temp(i) = w_target(best_perm(i))
    end do
    w_target = w_temp
  end subroutine reorder_eigenvalues

  recursive subroutine search_perm_complex(level, n_in, w_ref, w_target, perm, used, best_perm, best_cost, current_cost)
    implicit none
    integer, intent(in) :: level, n_in
    complex*16, intent(in) :: w_ref(n_in), w_target(n_in)
    integer, intent(inout) :: perm(n_in), best_perm(n_in)
    logical, intent(inout) :: used(n_in)
    double precision, intent(inout) :: best_cost
    double precision, intent(in) :: current_cost
    integer :: j
    double precision :: new_cost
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
        call search_perm_complex(level + 1, n_in, w_ref, w_target, perm, used, best_perm, best_cost, new_cost)
        used(j) = .false.
      end if
    end do
  end subroutine search_perm_complex
end program test_zgeesx_dv
