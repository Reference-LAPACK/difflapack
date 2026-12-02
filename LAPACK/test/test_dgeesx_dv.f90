program test_dgeesx_dv
  implicit none
  integer, parameter :: n = 4, lda = n, ldvs = n, ndir = 2
  integer :: info, sdim, lwork, liwork
  double precision :: a(lda, n), ad(ndir, lda, n)
  double precision :: wr(n), wrd(ndir, n), wi(n), wid(ndir, n)
  double precision :: vs(ldvs, n), vsd(ndir, ldvs, n)
  double precision :: rconde, rcondv
  double precision, allocatable :: work(:), workd(:,:)
  integer, allocatable :: iwork(:)
  logical :: bwork(n)
  double precision :: a_orig(lda, n), ad_orig(ndir, lda, n)
  double precision :: wr_forward(n), wi_forward(n), wr_backward(n), wi_backward(n)
  double precision :: vs_dummy(ldvs, n)
  integer :: i, j, k, idir, iseed(4)
  integer :: n_validated, n_skipped_cluster
  double precision :: rval1(1), h_val, eps_val, cluster_tol, sep_i, scale_i
  double precision :: rel_err, max_rel_err, deriv_floor, fail_tol, fd_val
  logical :: pass

  logical, external :: sel_dummy_dgeesx

  lwork = 6*n
  liwork = 1
  allocate(work(lwork), workd(ndir, lwork), iwork(liwork))

  iseed = (/2420, 2713, 2606, 3967/)

  a_orig = 0.0d0
  do i = 1, n
    a_orig(i, i) = dble(i) * 2.0d0
  end do
  do j = 1, n
    do i = 1, n
      if (i /= j) then
        call dlarnv(1, iseed, 1, rval1)
        a_orig(i, j) = 0.15d0 * (rval1(1) * 2.0d0 - 1.0d0)
      end if
    end do
  end do
  do idir = 1, ndir
    do j = 1, n
      do i = 1, n
        call dlarnv(1, iseed, 1, rval1)
        ad_orig(idir, i, j) = 1.0d-3 * (2.0d0 * rval1(1) - 1.0d0)
      end do
    end do
  end do

  a = a_orig
  ad = ad_orig
  call dgeesx_dv('V', 'N', sel_dummy_dgeesx, 'N', n, a, ad, lda, sdim, wr, wrd, &
                 wi, wid, vs, vsd, ldvs, rconde, rcondv, &
                 work, workd, lwork, iwork, liwork, bwork, info, ndir)
  if (info == -200) then
    write(*,*) 'SKIP: Repeated eigenvalues detected (INFO=-200)'
    stop 0
  else if (info /= 0) then
    write(*,*) 'FAIL: DGEESX_DV info =', info
    stop 1
  end if

  h_val = 1.0d-6
  eps_val = epsilon(1.0d0)
  cluster_tol = 64.0d0 * sqrt(eps_val)
  deriv_floor = 1.0d-6
  fail_tol = 1.0d-3
  n_validated = 0
  n_skipped_cluster = 0
  max_rel_err = 0.0d0
  pass = .true.

  do idir = 1, ndir
    a = a_orig + h_val * ad_orig(idir, :, :)
    call dgeesx('V', 'N', sel_dummy_dgeesx, 'N', n, a, lda, sdim, wr_forward, wi_forward, &
                vs_dummy, ldvs, rconde, rcondv, work, lwork, iwork, liwork, bwork, info)
    if (info /= 0) cycle

    a = a_orig - h_val * ad_orig(idir, :, :)
    call dgeesx('V', 'N', sel_dummy_dgeesx, 'N', n, a, lda, sdim, wr_backward, wi_backward, &
                vs_dummy, ldvs, rconde, rcondv, work, lwork, iwork, liwork, bwork, info)
    if (info /= 0) cycle

    call reorder_real_eigs_sxdv(n, wr, wi, wr_forward, wi_forward)
    call reorder_real_eigs_sxdv(n, wr, wi, wr_backward, wi_backward)

    do i = 1, n
      sep_i = huge(1.0d0)
      do k = 1, n
        if (k /= i) sep_i = min(sep_i, sqrt((wr(i)-wr(k))**2 + (wi(i)-wi(k))**2))
      end do
      scale_i = max(1.0d0, sqrt(wr(i)**2 + wi(i)**2))
      if (sep_i <= cluster_tol * scale_i) then
        n_skipped_cluster = n_skipped_cluster + 1
        cycle
      end if

      fd_val = (wr_forward(i) - wr_backward(i)) / (2.0d0 * h_val)
      if (abs(wrd(idir, i)) > deriv_floor .or. abs(fd_val) > deriv_floor) then
        rel_err = abs(fd_val - wrd(idir, i)) / max(1.0d0, abs(fd_val), abs(wrd(idir, i)))
        max_rel_err = max(max_rel_err, rel_err)
        n_validated = n_validated + 1
        if (rel_err > fail_tol) pass = .false.
      end if

      fd_val = (wi_forward(i) - wi_backward(i)) / (2.0d0 * h_val)
      if (abs(wid(idir, i)) > deriv_floor .or. abs(fd_val) > deriv_floor) then
        rel_err = abs(fd_val - wid(idir, i)) / max(1.0d0, abs(fd_val), abs(wid(idir, i)))
        max_rel_err = max(max_rel_err, rel_err)
        n_validated = n_validated + 1
        if (rel_err > fail_tol) pass = .false.
      end if
    end do
  end do

  write(*,*) 'Validated eigenvalue derivatives:', n_validated
  write(*,*) 'Skipped (clustered):', n_skipped_cluster
  write(*,*) 'Max rel error:', max_rel_err
  if (.not. pass .and. n_validated > 0) stop 1
  deallocate(work, workd, iwork)

end program test_dgeesx_dv

logical function sel_dummy_dgeesx(wr, wi)
  double precision, intent(in) :: wr, wi
  sel_dummy_dgeesx = .true.
end function sel_dummy_dgeesx

subroutine reorder_real_eigs_sxdv(n_in, wr_ref, wi_ref, wr_tgt, wi_tgt)
  implicit none
  integer, intent(in) :: n_in
  double precision, intent(in) :: wr_ref(n_in), wi_ref(n_in)
  double precision, intent(inout) :: wr_tgt(n_in), wi_tgt(n_in)
  integer :: i, perm(n_in), best_perm(n_in)
  logical :: used(n_in)
  double precision :: best_cost, wr_tmp(n_in), wi_tmp(n_in)
  best_cost = huge(1.0d0)
  used = .false.
  call search_perm_sxdv(1, n_in, wr_ref, wi_ref, wr_tgt, wi_tgt, perm, used, best_perm, best_cost, 0.0d0)
  do i = 1, n_in
    wr_tmp(i) = wr_tgt(best_perm(i))
    wi_tmp(i) = wi_tgt(best_perm(i))
  end do
  wr_tgt = wr_tmp
  wi_tgt = wi_tmp
end subroutine reorder_real_eigs_sxdv

recursive subroutine search_perm_sxdv(level, n_in, wr_ref, wi_ref, wr_tgt, wi_tgt, &
                                      perm, used, best_perm, best_cost, current_cost)
  implicit none
  integer, intent(in) :: level, n_in
  double precision, intent(in) :: wr_ref(n_in), wi_ref(n_in), wr_tgt(n_in), wi_tgt(n_in)
  integer, intent(inout) :: perm(n_in), best_perm(n_in)
  logical, intent(inout) :: used(n_in)
  double precision, intent(inout) :: best_cost
  double precision, intent(in) :: current_cost
  integer :: jj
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
  do jj = 1, n_in
    if (.not. used(jj)) then
      perm(level) = jj
      used(jj) = .true.
      new_cost = current_cost + sqrt((wr_ref(level) - wr_tgt(jj))**2 + (wi_ref(level) - wi_tgt(jj))**2)
      call search_perm_sxdv(level + 1, n_in, wr_ref, wi_ref, wr_tgt, wi_tgt, perm, used, best_perm, best_cost, new_cost)
      used(jj) = .false.
    end if
  end do
end subroutine search_perm_sxdv
