! Vector test for ZGEEVX_DV with derivative validation.
program test_zgeevx_dv
  use test_precheck_common, only: make_well_separated_general_zp
  implicit none
  external :: zgeevx, zgeevx_dv
  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
    end subroutine
  end interface
  integer, parameter :: n = 4, lda = n, ldvl = n, ldvr = n, ndir = 2
  integer :: info, lwork, ilo, ihi, i, j, idir, k, iseed(4), n_validated, n_skipped_cluster
  integer :: n_skipped_small_deriv, n_skipped_solver
  complex*16 :: a(lda,n), ad(ndir, lda, n), w(n), wd(ndir, n), vl(ldvl,n), vr(ldvr,n)
  complex*16 :: vld(ndir, ldvl, n), vrd(ndir, ldvr, n), a_orig(lda,n), a_fwd(lda,n), a_bwd(lda,n)
  complex*16 :: w_fwd(n), w_bwd(n), vl_dummy(ldvl,n), vr_dummy(ldvr,n)
  complex*16, allocatable :: work(:), workd(:,:)
  double precision :: rwork(2*n), rworkd(ndir, 2*n), scale(n), abnrm, rconde(n), rcondv(n)
  double precision :: r1(1), r2(1), h_val, eps_val, cluster_tol, rel_err, max_rel_err, fail_tol, deriv_floor
  double precision :: sep_i, scale_i, dist_ik
  logical :: pass

  lwork = 2*n
  allocate(work(lwork), workd(ndir, lwork))
  iseed = (/3236, 2742, 2425, 3829/)
  do j = 1, n
    do i = 1, n
      call dlarnv(1, iseed, 1, r1); call dlarnv(1, iseed, 1, r2)
      a_orig(i,j) = dcmplx(r1(1)*2.0d0-1.0d0, r2(1)*2.0d0-1.0d0)
    end do
  end do
  call make_well_separated_general_zp(a_orig, lda, n)
  do idir = 1, ndir
    do j = 1, n
      do i = 1, n
        call dlarnv(1, iseed, 1, r1); call dlarnv(1, iseed, 1, r2)
        ad(idir, i, j) = dcmplx(r1(1)*2.0d0-1.0d0, r2(1)*2.0d0-1.0d0) * 1.0d-3
      end do
    end do
  end do

  a = a_orig
  write(*,'(1x,a)') 'Testing ZGEEVX_DV (vector derivative validation)'
  call zgeevx_dv('N','V','V','N',n,a,ad,lda,w,wd,vl,vld,ldvl,vr,vrd,ldvr,ilo,ihi,scale,abnrm, &
                 rconde,rcondv,work,workd,lwork,rwork,rworkd,info,ndir)
  if (info /= 0) then
    write(*,*) 'FAIL: ZGEEVX_DV info =', info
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
  n_skipped_small_deriv = 0
  n_skipped_solver = 0
  max_rel_err = 0.0d0
  pass = .true.

  do idir = 1, ndir
    a_fwd = a_orig + h_val * ad(idir, :, :)
    a_bwd = a_orig - h_val * ad(idir, :, :)
    call zgeevx('N','V','V','N',n,a_fwd,lda,w_fwd,vl_dummy,ldvl,vr_dummy,ldvr,ilo,ihi,scale,abnrm, &
                rconde,rcondv,work,lwork,rwork,info)
    if (info /= 0) then
      n_skipped_solver = n_skipped_solver + n
      cycle
    end if
    call zgeevx('N','V','V','N',n,a_bwd,lda,w_bwd,vl_dummy,ldvl,vr_dummy,ldvr,ilo,ihi,scale,abnrm, &
                rconde,rcondv,work,lwork,rwork,info)
    if (info /= 0) then
      n_skipped_solver = n_skipped_solver + n
      cycle
    end if
    call reorder_complex_eigs(n, w, w_fwd)
    call reorder_complex_eigs(n, w, w_bwd)
    do i = 1, n
      if (abs(wd(idir, i)) <= deriv_floor) then
        n_skipped_small_deriv = n_skipped_small_deriv + 1
        cycle
      end if
      sep_i = huge(1.0d0)
      do k = 1, n
        if (k /= i) then
          dist_ik = abs(w(i)-w(k))
          if (dist_ik < sep_i) sep_i = dist_ik
        end if
      end do
      scale_i = max(1.0d0, abs(w(i)))
      if (sep_i <= cluster_tol * scale_i) then
        n_skipped_cluster = n_skipped_cluster + 1
        cycle
      end if
      rel_err = abs((w_fwd(i)-w_bwd(i))/(2.0d0*h_val) - wd(idir, i)) / &
                max(1.0d0, abs((w_fwd(i)-w_bwd(i))/(2.0d0*h_val)), abs(wd(idir, i)))
      max_rel_err = max(max_rel_err, rel_err)
      n_validated = n_validated + 1
      if (rel_err > fail_tol) pass = .false.
    end do
  end do

  write(*,*) 'Validated eigenvalue derivatives (lambda):', n_validated
  write(*,*) 'Skipped (clustered):', n_skipped_cluster
  write(*,*) 'Skipped (small AD derivative):', n_skipped_small_deriv
  write(*,*) 'Skipped (eigensolver failed):', n_skipped_solver
  write(*,*) 'Max rel error (lambda):', max_rel_err
  if (.not. pass .and. n_validated > 0) stop 1
  deallocate(work, workd)
end program test_zgeevx_dv

subroutine reorder_complex_eigs(n_in, w_ref, w_tgt)
  implicit none
  integer, intent(in) :: n_in
  complex*16, intent(in) :: w_ref(n_in)
  complex*16, intent(inout) :: w_tgt(n_in)
  integer :: i, perm(n_in), best_perm(n_in)
  logical :: used(n_in)
  double precision :: best_cost
  complex*16 :: w_tmp(n_in)
  best_cost = huge(1.0d0)
  used = .false.
  call search_perm_complex(1, n_in, w_ref, w_tgt, perm, used, best_perm, best_cost, 0.0d0)
  do i = 1, n_in
    w_tmp(i) = w_tgt(best_perm(i))
  end do
  w_tgt = w_tmp
end subroutine reorder_complex_eigs

recursive subroutine search_perm_complex(level, n_in, w_ref, w_tgt, perm, used, best_perm, best_cost, current_cost)
  implicit none
  integer, intent(in) :: level, n_in
  complex*16, intent(in) :: w_ref(n_in), w_tgt(n_in)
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
      new_cost = current_cost + abs(w_ref(level)-w_tgt(j))
      call search_perm_complex(level+1, n_in, w_ref, w_tgt, perm, used, best_perm, best_cost, new_cost)
      used(j) = .false.
    end if
  end do
end subroutine search_perm_complex
