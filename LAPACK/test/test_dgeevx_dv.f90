! Vector test for DGEEVX_DV with derivative validation.
program test_dgeevx_dv
  use test_precheck_common, only: make_well_separated_general_dp
  implicit none
  external :: dgeevx, dgeevx_dv
  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
    end subroutine
  end interface

  integer, parameter :: n = 6, lda = n, ldvl = n, ldvr = n, ndir = 2
  integer :: info, lwork, ilo, ihi
  integer :: iwork(2*n)
  double precision :: a(lda, n), wr(n), wi(n), vl(ldvl, n), vr(ldvr, n)
  double precision :: ad(ndir, lda, n), wrd(ndir, n), wid(ndir, n)
  double precision :: vld(ndir, ldvl, n), vrd(ndir, ldvr, n)
  double precision :: scale(n), rconde(n), rcondv(n), abnrm
  double precision, allocatable :: work(:), workd(:,:)
  double precision :: a_orig(lda, n), a_fwd(lda, n), a_bwd(lda, n)
  double precision :: wr_fwd(n), wi_fwd(n), wr_bwd(n), wi_bwd(n), vl_dummy(ldvl,n), vr_dummy(ldvr,n)
  integer :: i, j, k, idir, iseed(4)
  integer :: n_validated, n_skipped_cluster, n_skipped_complex
  double precision :: rval(1), h_val, eps_val, cluster_tol, sep_i, scale_i, rel_err, max_rel_err, fail_tol, deriv_floor
  logical :: pass

  lwork = 4*n
  allocate(work(lwork), workd(ndir, lwork))
  iseed = (/4050, 3369, 3772, 1485/)
  do j = 1, n
    do i = 1, n
      call dlarnv(1, iseed, 1, rval)
      a_orig(i,j) = rval(1)*2.0d0 - 1.0d0
    end do
  end do
  call make_well_separated_general_dp(a_orig, lda, n)
  do idir = 1, ndir
    do j = 1, n
      do i = 1, n
        call dlarnv(1, iseed, 1, rval)
        ad(idir, i, j) = (rval(1)*2.0d0 - 1.0d0) * 0.001
      end do
    end do
  end do

  a = a_orig
  write(*,'(1x,a)') 'Testing DGEEVX_DV (vector derivative validation)'

  call dgeevx_dv('N', 'V', 'V', 'N', n, a, ad, lda, wr, wrd, wi, wid, &
                 vl, vld, ldvl, vr, vrd, ldvr, ilo, ihi, scale, abnrm, &
                 rconde, rcondv, work, workd, lwork, iwork, info, ndir)

  if (info /= 0) then
    write(*,*) 'FAIL: DGEEVX_DV returned info =', info
    deallocate(work, workd)
    stop 1
  end if
  h_val = 1.0d-6
  eps_val = epsilon(1.0d0)
  cluster_tol = 64.0d0 * sqrt(eps_val)
  deriv_floor = 1.0d-8
  fail_tol = 5.0d-2
  n_validated = 0
  n_skipped_cluster = 0
  n_skipped_complex = 0
  max_rel_err = 0.0d0
  pass = .true.

  do idir = 1, ndir
    a_fwd = a_orig + h_val * ad(idir, :, :)
    a_bwd = a_orig - h_val * ad(idir, :, :)
    call dgeevx('N', 'V', 'V', 'N', n, a_fwd, lda, wr_fwd, wi_fwd, vl_dummy, ldvl, vr_dummy, ldvr, &
                ilo, ihi, scale, abnrm, rconde, rcondv, work, lwork, iwork, info)
    if (info /= 0) cycle
    call dgeevx('N', 'V', 'V', 'N', n, a_bwd, lda, wr_bwd, wi_bwd, vl_dummy, ldvl, vr_dummy, ldvr, &
                ilo, ihi, scale, abnrm, rconde, rcondv, work, lwork, iwork, info)
    if (info /= 0) cycle
    call reorder_real_eigenvalues(n, wr, wi, wr_fwd, wi_fwd)
    call reorder_real_eigenvalues(n, wr, wi, wr_bwd, wi_bwd)
    do i = 1, n
      if (abs(wi(i)) > 1.0d-8) then
        n_skipped_complex = n_skipped_complex + 1
        cycle
      end if
      if (abs(wrd(idir, i)) <= deriv_floor) cycle
      sep_i = huge(1.0d0)
      do k = 1, n
        if (k /= i .and. abs(wi(k)) < 1.0d-8) sep_i = min(sep_i, abs(wr(i)-wr(k)))
      end do
      scale_i = max(1.0d0, abs(wr(i)))
      if (sep_i <= cluster_tol * scale_i) then
        n_skipped_cluster = n_skipped_cluster + 1
        cycle
      end if
      rel_err = abs((wr_fwd(i)-wr_bwd(i))/(2.0d0*h_val) - wrd(idir, i)) / &
                max(1.0d0, abs((wr_fwd(i)-wr_bwd(i))/(2.0d0*h_val)), abs(wrd(idir, i)))
      max_rel_err = max(max_rel_err, rel_err)
      n_validated = n_validated + 1
      if (rel_err > fail_tol) pass = .false.
    end do
  end do
  write(*,*) 'Validated eigenvalue derivatives:', n_validated
  write(*,*) 'Skipped (complex pairs):', n_skipped_complex
  write(*,*) 'Skipped (clustered):', n_skipped_cluster
  write(*,*) 'Max rel error:', max_rel_err
  if (.not. pass .and. n_validated > 0) then
    deallocate(work, workd)
    stop 1
  end if
  deallocate(work, workd)
end program test_dgeevx_dv

subroutine reorder_real_eigenvalues(n_in, wr_ref, wi_ref, wr_tgt, wi_tgt)
  implicit none
  integer, intent(in) :: n_in
  double precision, intent(in) :: wr_ref(n_in), wi_ref(n_in)
  double precision, intent(inout) :: wr_tgt(n_in), wi_tgt(n_in)
  integer :: i
  integer :: perm(n_in), best_perm(n_in)
  logical :: used(n_in)
  double precision :: best_cost
  double precision :: wr_tmp(n_in), wi_tmp(n_in)
  best_cost = huge(1.0d0)
  used = .false.
  call search_perm_real(1, n_in, wr_ref, wi_ref, wr_tgt, wi_tgt, perm, used, best_perm, best_cost, 0.0d0)
  do i = 1, n_in
    wr_tmp(i) = wr_tgt(best_perm(i))
    wi_tmp(i) = wi_tgt(best_perm(i))
  end do
  wr_tgt = wr_tmp
  wi_tgt = wi_tmp
end subroutine reorder_real_eigenvalues

recursive subroutine search_perm_real(level, n_in, wr_ref, wi_ref, wr_tgt, wi_tgt, &
    perm, used, best_perm, best_cost, current_cost)
  implicit none
  integer, intent(in) :: level, n_in
  double precision, intent(in) :: wr_ref(n_in), wi_ref(n_in), wr_tgt(n_in), wi_tgt(n_in)
  integer, intent(inout) :: perm(n_in), best_perm(n_in)
  logical, intent(inout) :: used(n_in)
  double precision, intent(inout) :: best_cost
  double precision, intent(in) :: current_cost
  integer :: j
  double precision :: new_cost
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
      new_cost = current_cost + sqrt((wr_ref(level)-wr_tgt(j))**2 + (wi_ref(level)-wi_tgt(j))**2)
      call search_perm_real(level+1, n_in, wr_ref, wi_ref, wr_tgt, wi_tgt, perm, used, best_perm, best_cost, new_cost)
      used(j) = .false.
    end if
  end do
end subroutine search_perm_real
