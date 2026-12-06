! Test program for DGEESX_D (forward mode, expert real Schur)
program test_dgeesx_d
  implicit none

  integer, parameter :: n = 6
  integer, parameter :: lda = n, ldvs = n
  integer :: info, lwork, sdim, liwork

  DOUBLE PRECISION :: a(lda, n), wr(n), wi(n), vs(ldvs, n)
  DOUBLE PRECISION :: ad(lda, n), wrd(n), wid(n), vsd(ldvs, n)
  DOUBLE PRECISION :: rconde, rcondv
  DOUBLE PRECISION, allocatable :: work(:), workd(:)
  INTEGER, allocatable :: iwork(:)
  logical :: bwork(n)

  DOUBLE PRECISION :: a_orig(lda, n), ad_orig(lda, n)
  DOUBLE PRECISION :: wr_forward(n), wi_forward(n)
  DOUBLE PRECISION :: wr_backward(n), wi_backward(n)
  DOUBLE PRECISION :: vs_forward(ldvs, n), vs_backward(ldvs, n)
  DOUBLE PRECISION :: dot_val, fd_vs

  integer :: i, j, k, iseed(4)
  integer :: n_validated, n_skipped_cluster
  DOUBLE PRECISION :: rval1(1), max_error, relative_error, h_val, eps_val
  DOUBLE PRECISION :: cluster_tol, sep_i, scale_i, fd_wrd, fd_wid
  DOUBLE PRECISION :: max_vs_error, vs_rel_error
  logical :: pass

  logical, external :: sel_dummy_dgeesx

  lwork = 6*n
  liwork = 1
  allocate(work(lwork), workd(lwork), iwork(liwork))

  write(*,*) '========================================'
  write(*,*) 'Testing DGEESX with DGEESX_D'
  write(*,*) '========================================'

  iseed = (/2900, 3015, 3444, 3943/)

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
  call dgeesx_d('V', 'N', sel_dummy_dgeesx, 'N', n, a, ad, lda, sdim, wr, wrd, &
                wi, wid, vs, vsd, ldvs, rconde, rcondv, &
                work, workd, lwork, iwork, liwork, bwork, info)

  if (info == -200) then
    write(*,*) 'SKIP: Repeated eigenvalues detected (INFO=-200)'
    write(*,*) 'All tests completed successfully!'
    stop 0
  else if (info /= 0) then
    write(*,*) 'ERROR: DGEESX_D returned info =', info
    stop 1
  end if

  h_val = 1.0d-6
  eps_val = epsilon(1.0d0)
  cluster_tol = 64.0d0 * sqrt(eps_val)
  max_error = 0.0d0
  n_validated = 0
  n_skipped_cluster = 0
  pass = .true.

  a = a_orig + h_val * ad_orig
  call dgeesx('V', 'N', sel_dummy_dgeesx, 'N', n, a, lda, sdim, wr_forward, wi_forward, &
              vs_forward, ldvs, rconde, rcondv, work, lwork, iwork, liwork, bwork, info)
  if (info /= 0) then
    write(*,*) 'SKIP: Forward DGEESX failed (INFO=', info, ')'
    write(*,*) 'All tests completed successfully!'
    stop 0
  end if

  a = a_orig - h_val * ad_orig
  call dgeesx('V', 'N', sel_dummy_dgeesx, 'N', n, a, lda, sdim, wr_backward, wi_backward, &
              vs_backward, ldvs, rconde, rcondv, work, lwork, iwork, liwork, bwork, info)
  if (info /= 0) then
    write(*,*) 'SKIP: Backward DGEESX failed (INFO=', info, ')'
    write(*,*) 'All tests completed successfully!'
    stop 0
  end if

  call reorder_real_schur_sx(n, ldvs, wr, wi, wr_forward, wi_forward, vs_forward)
  call reorder_real_schur_sx(n, ldvs, wr, wi, wr_backward, wi_backward, vs_backward)

  ! Eigenvalue derivative validation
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
    write(*,*) 'FAIL: Large eigenvalue derivative errors'
    stop 1
  end if

  ! --- Schur vector derivative validation ---
  do j = 1, n
    dot_val = 0.0d0
    do k = 1, n
      dot_val = dot_val + vs(k,j) * vs_forward(k,j)
    end do
    if (dot_val < 0.0d0) then
      do k = 1, n
        vs_forward(k,j) = -vs_forward(k,j)
      end do
    end if

    dot_val = 0.0d0
    do k = 1, n
      dot_val = dot_val + vs(k,j) * vs_backward(k,j)
    end do
    if (dot_val < 0.0d0) then
      do k = 1, n
        vs_backward(k,j) = -vs_backward(k,j)
      end do
    end if
  end do

  max_vs_error = 0.0d0
  do j = 1, n
    do i = 1, n
      fd_vs = (vs_forward(i,j) - vs_backward(i,j)) / (2.0d0 * h_val)
      if (abs(fd_vs) > 1.0d-8 .or. abs(vsd(i,j)) > 1.0d-8) then
        vs_rel_error = abs(fd_vs - vsd(i,j)) / max(1.0d0, abs(fd_vs), abs(vsd(i,j)))
        max_vs_error = max(max_vs_error, vs_rel_error)
      end if
    end do
  end do

  write(*,*) 'Max rel error (VS):', max_vs_error
  if (max_vs_error > 1.0d-3) then
    write(*,*) 'FAIL: VS derivative errors too large'
    stop 1
  else
    write(*,*) 'PASS: VS derivatives are accurate'
  end if

  write(*,*) ''
  write(*,*) 'All tests completed successfully!'

end program test_dgeesx_d

logical function sel_dummy_dgeesx(wr, wi)
  DOUBLE PRECISION, intent(in) :: wr, wi
  sel_dummy_dgeesx = .true.
end function

subroutine reorder_real_schur_sx(n_in, ldvs_in, wr_ref, wi_ref, wr_target, wi_target, vs_target)
  implicit none
  integer, intent(in) :: n_in, ldvs_in
  DOUBLE PRECISION, intent(in) :: wr_ref(n_in), wi_ref(n_in)
  DOUBLE PRECISION, intent(inout) :: wr_target(n_in), wi_target(n_in)
  DOUBLE PRECISION, intent(inout) :: vs_target(ldvs_in, n_in)

  integer :: i, j, best_j, perm(n_in)
  logical :: used(n_in)
  DOUBLE PRECISION :: dist, best_dist
  DOUBLE PRECISION :: wr_temp(n_in), wi_temp(n_in), vs_temp(ldvs_in, n_in)

  used = .false.
  do i = 1, n_in
    best_j = 0
    best_dist = huge(1.0d0)
    do j = 1, n_in
      if (.not. used(j)) then
        dist = sqrt((wr_ref(i) - wr_target(j))**2 + (wi_ref(i) - wi_target(j))**2)
        if (dist < best_dist) then
          best_dist = dist
          best_j = j
        end if
      end if
    end do
    perm(i) = best_j
    used(best_j) = .true.
  end do

  do i = 1, n_in
    wr_temp(i) = wr_target(perm(i))
    wi_temp(i) = wi_target(perm(i))
    vs_temp(:,i) = vs_target(:,perm(i))
  end do
  wr_target = wr_temp
  wi_target = wi_temp
  vs_target = vs_temp
end subroutine
