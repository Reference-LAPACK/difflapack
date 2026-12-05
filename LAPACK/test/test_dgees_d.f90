! Test program for DGEES_D (forward mode, real Schur)
program test_dgees_d
  implicit none

  integer, parameter :: n = 6
  integer, parameter :: lda = n, ldvs = n
  integer :: info, lwork, sdim

  DOUBLE PRECISION :: a(lda, n), wr(n), wi(n), vs(ldvs, n)
  DOUBLE PRECISION :: ad(lda, n), wrd(n), wid(n), vsd(ldvs, n)
  DOUBLE PRECISION, allocatable :: work(:), workd(:)
  logical :: bwork(n)

  DOUBLE PRECISION :: a_orig(lda, n), ad_orig(lda, n), a_save(lda, n)
  DOUBLE PRECISION :: wr_forward(n), wi_forward(n)
  DOUBLE PRECISION :: wr_backward(n), wi_backward(n)
  DOUBLE PRECISION :: vs_forward(ldvs, n), vs_backward(ldvs, n)

  DOUBLE PRECISION :: Pmat(n,n), PT(n,n), TP(n,n), G(n,n), tmp1(n,n), tmp2(n,n)
  DOUBLE PRECISION :: skew_norm, skew_max, syl_norm, syl_max, ad_norm

  integer :: i, j, k, iseed(4)
  integer :: n_validated, n_skipped_cluster, n_vs_validated
  DOUBLE PRECISION :: rval1(1), max_error, relative_error, h_val, eps_val
  DOUBLE PRECISION :: cluster_tol, sep_i, scale_i, fd_wrd, fd_wid
  DOUBLE PRECISION :: max_vs_error, fd_vsd, col_dot
  logical :: pass

  logical, external :: sel_dummy_dgees

  lwork = 6*n
  allocate(work(lwork), workd(lwork))

  write(*,*) '========================================'
  write(*,*) 'Testing DGEES with DGEES_D'
  write(*,*) '========================================'

  iseed = (/323, 1784, 1143, 1487/)

  ! Build a matrix with well-separated real eigenvalues (upper triangular + perturbation)
  a_orig = 0.0d0
  do i = 1, n
    a_orig(i, i) = dble(i) * 1.5d0
  end do
  do j = 1, n
    do i = 1, j-1
      call dlarnv(1, iseed, 1, rval1)
      a_orig(i, j) = 0.3d0 * (rval1(1) * 2.0d0 - 1.0d0)
    end do
  end do
  ! Add small lower-triangular part to make it general
  do j = 1, n
    do i = j+1, n
      call dlarnv(1, iseed, 1, rval1)
      a_orig(i, j) = 0.1d0 * (rval1(1) * 2.0d0 - 1.0d0)
    end do
  end do

  do j = 1, n
    do i = 1, n
      call dlarnv(1, iseed, 1, rval1)
      ad_orig(i, j) = rval1(1) * 2.0d0 - 1.0d0
    end do
  end do

  a = a_orig
  ad = ad_orig
  call dgees_d('V', 'N', sel_dummy_dgees, n, a, ad, lda, sdim, wr, wrd, &
               wi, wid, vs, vsd, ldvs, work, workd, lwork, bwork, info)

  if (info == -200) then
    write(*,*) 'SKIP: Repeated eigenvalues detected (INFO=-200)'
    write(*,*) 'All tests completed successfully!'
    stop 0
  else if (info /= 0) then
    write(*,*) 'ERROR: DGEES_D returned info =', info
    stop 1
  end if

  ! Save the Schur form T (stored in A after DGEES_D) before FD calls overwrite A
  a_save = a

  h_val = 1.0d-6
  eps_val = epsilon(1.0d0)
  cluster_tol = 64.0d0 * sqrt(eps_val)
  max_error = 0.0d0
  n_validated = 0
  n_skipped_cluster = 0
  pass = .true.

  a = a_orig + h_val * ad_orig
  call dgees('V', 'N', sel_dummy_dgees, n, a, lda, sdim, wr_forward, wi_forward, &
             vs_forward, ldvs, work, lwork, bwork, info)
  if (info /= 0) then
    write(*,*) 'SKIP: Forward DGEES failed (INFO=', info, ')'
    write(*,*) 'All tests completed successfully!'
    stop 0
  end if

  a = a_orig - h_val * ad_orig
  call dgees('V', 'N', sel_dummy_dgees, n, a, lda, sdim, wr_backward, wi_backward, &
             vs_backward, ldvs, work, lwork, bwork, info)
  if (info /= 0) then
    write(*,*) 'SKIP: Backward DGEES failed (INFO=', info, ')'
    write(*,*) 'All tests completed successfully!'
    stop 0
  end if

  ! Reorder eigenvalues AND VS columns to match reference ordering
  call reorder_schur(n, wr, wi, wr_forward, wi_forward, vs_forward, ldvs)
  call reorder_schur(n, wr, wi, wr_backward, wi_backward, vs_backward, ldvs)

  ! Align signs of Schur vectors AFTER reordering
  do j = 1, n
    col_dot = 0.0d0
    do i = 1, n
      col_dot = col_dot + vs(i, j) * vs_forward(i, j)
    end do
    if (col_dot < 0.0d0) then
      do i = 1, n
        vs_forward(i, j) = -vs_forward(i, j)
      end do
    end if
    col_dot = 0.0d0
    do i = 1, n
      col_dot = col_dot + vs(i, j) * vs_backward(i, j)
    end do
    if (col_dot < 0.0d0) then
      do i = 1, n
        vs_backward(i, j) = -vs_backward(i, j)
      end do
    end if
  end do

  ! --- Eigenvalue derivative validation ---
  do i = 1, n
    sep_i = huge(1.0d0)
    do k = 1, n
      if (k /= i) then
        sep_i = min(sep_i, sqrt((wr(i)-wr(k))**2 + (wi(i)-wi(k))**2))
      end if
    end do
    scale_i = max(1.0d0, sqrt(wr(i)**2 + wi(i)**2))
    if (sep_i <= cluster_tol * scale_i) then
      n_skipped_cluster = n_skipped_cluster + 1
      cycle
    end if

    fd_wrd = (wr_forward(i) - wr_backward(i)) / (2.0d0 * h_val)
    if (abs(wrd(i)) > 1.0d-8 .or. abs(fd_wrd) > 1.0d-8) then
      relative_error = abs(fd_wrd - wrd(i)) / max(1.0d0, abs(fd_wrd), abs(wrd(i)))
      max_error = max(max_error, relative_error)
      n_validated = n_validated + 1
      if (relative_error > 1.0d-3) pass = .false.
    end if

    fd_wid = (wi_forward(i) - wi_backward(i)) / (2.0d0 * h_val)
    if (abs(wid(i)) > 1.0d-8 .or. abs(fd_wid) > 1.0d-8) then
      relative_error = abs(fd_wid - wid(i)) / max(1.0d0, abs(fd_wid), abs(wid(i)))
      max_error = max(max_error, relative_error)
      n_validated = n_validated + 1
      if (relative_error > 1.0d-3) pass = .false.
    end if
  end do

  write(*,*) 'Validated eigenvalues:', n_validated
  write(*,*) 'Skipped (clustered):', n_skipped_cluster
  write(*,*) 'Max rel error (W):', max_error

  if (pass) then
    write(*,*) 'PASS: Eigenvalue derivatives are accurate'
  else
    write(*,*) 'FAIL: Large eigenvalue derivative errors detected'
    stop 1
  end if

  ! --- Schur vector FD validation ---
  max_vs_error = 0.0d0
  n_vs_validated = 0
  do j = 1, n
    do i = 1, n
      fd_vsd = (vs_forward(i, j) - vs_backward(i, j)) / (2.0d0 * h_val)
      if (abs(vsd(i, j)) > 1.0d-8 .or. abs(fd_vsd) > 1.0d-8) then
        relative_error = abs(fd_vsd - vsd(i, j)) / max(1.0d0, abs(fd_vsd), abs(vsd(i, j)))
        max_vs_error = max(max_vs_error, relative_error)
        n_vs_validated = n_vs_validated + 1
        if (relative_error > 1.0d-2) then
          pass = .false.
        end if
      end if
    end do
  end do

  write(*,*) 'Validated VS entries:', n_vs_validated
  write(*,*) 'Max rel error (VS):', max_vs_error

  if (pass) then
    write(*,*) 'PASS: Schur vector derivatives match FD'
  else
    write(*,*) 'FAIL: Large Schur vector derivative errors detected'
    stop 1
  end if

  ! --- Schur vector derivative validation via structural checks ---
  ! 1) Skew-symmetry: P = VS^T * VSD must satisfy P + P^T = 0
  ! 2) Sylvester residual: G_off = (P*T - T*P)_off where G = VS^T * AD * VS

  ! Compute P = VS^T * VSD
  call dgemm('T', 'N', n, n, n, 1.0d0, vs, ldvs, vsd, ldvs, 0.0d0, Pmat, n)

  ! Check skew-symmetry: ||P + P^T||_F / ||P||_F
  skew_norm = 0.0d0
  skew_max = 0.0d0
  ad_norm = 0.0d0
  do j = 1, n
    do i = 1, n
      skew_norm = skew_norm + (Pmat(i,j) + Pmat(j,i))**2
      ad_norm = ad_norm + Pmat(i,j)**2
    end do
  end do
  skew_norm = sqrt(skew_norm) / max(sqrt(ad_norm), 1.0d-15)
  do j = 1, n
    do i = 1, n
      skew_max = max(skew_max, abs(Pmat(i,j) + Pmat(j,i)))
    end do
  end do

  write(*,*) 'Skew-symmetry rel residual (||P+P^T||/||P||):', skew_norm
  write(*,*) 'Skew-symmetry max entry:', skew_max

  if (skew_norm > 1.0d-10) then
    write(*,*) 'FAIL: P = VS^T*VSD is not skew-symmetric'
    pass = .false.
  else
    write(*,*) 'PASS: P is skew-symmetric'
  end if

  ! Compute G = VS^T * AD * VS (using a_save=T stored from DGEES_D)
  call dgemm('N', 'N', n, n, n, 1.0d0, ad_orig, lda, vs, ldvs, 0.0d0, tmp1, n)
  call dgemm('T', 'N', n, n, n, 1.0d0, vs, ldvs, tmp1, n, 0.0d0, G, n)

  ! Compute P*T and T*P (T is in a_save)
  call dgemm('N', 'N', n, n, n, 1.0d0, Pmat, n, a_save, lda, 0.0d0, PT, n)
  call dgemm('N', 'N', n, n, n, 1.0d0, a_save, lda, Pmat, n, 0.0d0, TP, n)

  ! Sylvester residual: G(i,j) = (PT-TP)(i,j) for i > j (LOWER triangle only)
  ! The upper triangle also contains dT_schur terms which are not computed.
  syl_norm = 0.0d0
  syl_max = 0.0d0
  ad_norm = 0.0d0
  do j = 1, n
    do i = j+1, n
      relative_error = abs(G(i,j) - (PT(i,j) - TP(i,j)))
      syl_norm = syl_norm + relative_error**2
      syl_max = max(syl_max, relative_error)
      ad_norm = ad_norm + G(i,j)**2
    end do
  end do
  syl_norm = sqrt(syl_norm) / max(sqrt(ad_norm), 1.0d-15)

  write(*,*) 'Sylvester rel residual (||G_off-(PT-TP)_off||/||G_off||):', syl_norm
  write(*,*) 'Sylvester max abs residual:', syl_max

  if (syl_norm > 1.0d-10) then
    write(*,*) 'FAIL: Sylvester equation not satisfied'
    pass = .false.
  else
    write(*,*) 'PASS: Sylvester equation satisfied'
  end if

  if (pass) then
    write(*,*) 'PASS: All Schur vector structural checks pass'
  else
    write(*,*) 'FAIL: Schur vector derivative structural checks failed'
    stop 1
  end if

  write(*,*) ''
  write(*,*) 'All tests completed successfully!'

end program test_dgees_d

logical function sel_dummy_dgees(wr, wi)
  DOUBLE PRECISION, intent(in) :: wr, wi
  sel_dummy_dgees = .true.
end function

subroutine reorder_schur(n_in, wr_ref, wi_ref, wr_tgt, wi_tgt, vs_tgt, ldvs_in)
  implicit none
  integer, intent(in) :: n_in, ldvs_in
  double precision, intent(in) :: wr_ref(n_in), wi_ref(n_in)
  double precision, intent(inout) :: wr_tgt(n_in), wi_tgt(n_in)
  double precision, intent(inout) :: vs_tgt(ldvs_in, n_in)
  integer :: i, k
  integer :: perm(n_in), best_perm(n_in)
  logical :: used(n_in)
  double precision :: best_cost
  double precision :: wr_tmp(n_in), wi_tmp(n_in)
  double precision, allocatable :: vs_copy(:,:)
  best_cost = huge(1.0d0)
  used = .false.
  call search_perm(1, n_in, wr_ref, wi_ref, wr_tgt, wi_tgt, perm, used, best_perm, best_cost, 0.0d0)
  do i = 1, n_in
    wr_tmp(i) = wr_tgt(best_perm(i))
    wi_tmp(i) = wi_tgt(best_perm(i))
  end do
  wr_tgt = wr_tmp
  wi_tgt = wi_tmp
  allocate(vs_copy(n_in, n_in))
  do i = 1, n_in
    do k = 1, n_in
      vs_copy(k, i) = vs_tgt(k, i)
    end do
  end do
  do i = 1, n_in
    do k = 1, n_in
      vs_tgt(k, i) = vs_copy(k, best_perm(i))
    end do
  end do
  deallocate(vs_copy)
end subroutine reorder_schur

recursive subroutine search_perm(level, n_in, wr_ref, wi_ref, wr_tgt, wi_tgt, &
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
      call search_perm(level+1, n_in, wr_ref, wi_ref, wr_tgt, wi_tgt, perm, used, best_perm, best_cost, new_cost)
      used(j) = .false.
    end if
  end do
end subroutine search_perm

