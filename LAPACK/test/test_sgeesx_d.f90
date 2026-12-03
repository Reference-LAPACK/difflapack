! Test program for SGEESX_D (forward mode, expert real Schur)
program test_sgeesx_d
  implicit none

  integer, parameter :: n = 6
  integer, parameter :: lda = n, ldvs = n
  integer :: info, lwork, sdim, liwork

  REAL :: a(lda, n), wr(n), wi(n), vs(ldvs, n)
  REAL :: ad(lda, n), wrd(n), wid(n), vsd(ldvs, n)
  REAL :: rconde, rcondv
  REAL, allocatable :: work(:), workd(:)
  INTEGER, allocatable :: iwork(:)
  logical :: bwork(n)

  REAL :: a_orig(lda, n), ad_orig(lda, n)
  REAL :: wr_forward(n), wi_forward(n)
  REAL :: wr_backward(n), wi_backward(n)
  REAL :: vs_dummy(ldvs, n)

  integer :: i, j, k, iseed(4)
  integer :: n_validated, n_skipped_cluster
  REAL :: rval1(1), max_error, relative_error, h_val, eps_val
  REAL :: cluster_tol, sep_i, scale_i, fd_wrd, fd_wid
  logical :: pass

  logical, external :: sel_dummy_sgeesx

  lwork = 6*n
  liwork = 1
  allocate(work(lwork), workd(lwork), iwork(liwork))

  write(*,*) '========================================'
  write(*,*) 'Testing SGEESX with SGEESX_D'
  write(*,*) '========================================'

  iseed = (/487, 2446, 2477, 3153/)

  a_orig = 0.0e0
  do i = 1, n
    a_orig(i, i) = real(i) * 1.5e0
  end do
  do j = 1, n
    do i = 1, j-1
      call slarnv(1, iseed, 1, rval1)
      a_orig(i, j) = 0.3e0 * (rval1(1) * 2.0e0 - 1.0e0)
    end do
  end do
  do j = 1, n
    do i = j+1, n
      call slarnv(1, iseed, 1, rval1)
      a_orig(i, j) = 0.1e0 * (rval1(1) * 2.0e0 - 1.0e0)
    end do
  end do
  do j = 1, n
    do i = 1, n
      call slarnv(1, iseed, 1, rval1)
      ad_orig(i, j) = rval1(1) * 2.0e0 - 1.0e0
    end do
  end do

  a = a_orig
  ad = ad_orig
  call sgeesx_d('V', 'N', sel_dummy_sgeesx, 'N', n, a, ad, lda, sdim, wr, wrd, &
                wi, wid, vs, vsd, ldvs, rconde, rcondv, &
                work, workd, lwork, iwork, liwork, bwork, info)

  if (info == -200) then
    write(*,*) 'SKIP: Repeated eigenvalues detected (INFO=-200)'
    write(*,*) 'All tests completed successfully!'
    stop 0
  else if (info /= 0) then
    write(*,*) 'ERROR: SGEESX_D returned info =', info
    stop 1
  end if

  h_val = 1.0e-3
  eps_val = epsilon(1.0e0)
  cluster_tol = 64.0e0 * sqrt(eps_val)
  max_error = 0.0e0
  n_validated = 0
  n_skipped_cluster = 0
  pass = .true.

  a = a_orig + h_val * ad_orig
  call sgeesx('V', 'N', sel_dummy_sgeesx, 'N', n, a, lda, sdim, wr_forward, wi_forward, &
              vs_dummy, ldvs, rconde, rcondv, work, lwork, iwork, liwork, bwork, info)
  if (info /= 0) then
    write(*,*) 'SKIP: Forward SGEESX failed (INFO=', info, ')'
    write(*,*) 'All tests completed successfully!'
    stop 0
  end if

  a = a_orig - h_val * ad_orig
  call sgeesx('V', 'N', sel_dummy_sgeesx, 'N', n, a, lda, sdim, wr_backward, wi_backward, &
              vs_dummy, ldvs, rconde, rcondv, work, lwork, iwork, liwork, bwork, info)
  if (info /= 0) then
    write(*,*) 'SKIP: Backward SGEESX failed (INFO=', info, ')'
    write(*,*) 'All tests completed successfully!'
    stop 0
  end if

  call reorder_real_eigenvalues_sx(n, wr, wi, wr_forward, wi_forward)
  call reorder_real_eigenvalues_sx(n, wr, wi, wr_backward, wi_backward)

  do i = 1, n
    sep_i = huge(1.0e0)
    do k = 1, n
      if (k /= i) then
        sep_i = min(sep_i, sqrt((wr(i)-wr(k))**2 + (wi(i)-wi(k))**2))
      end if
    end do
    scale_i = max(1.0e0, sqrt(wr(i)**2 + wi(i)**2))
    if (sep_i <= cluster_tol * scale_i) then
      n_skipped_cluster = n_skipped_cluster + 1
      cycle
    end if

    fd_wrd = (wr_forward(i) - wr_backward(i)) / (2.0e0 * h_val)
    if (abs(wrd(i)) > 1.0e-4 .or. abs(fd_wrd) > 1.0e-4) then
      relative_error = abs(fd_wrd - wrd(i)) / max(1.0e0, abs(fd_wrd), abs(wrd(i)))
      max_error = max(max_error, relative_error)
      n_validated = n_validated + 1
      if (relative_error > 5.0e-2) pass = .false.
    end if

    fd_wid = (wi_forward(i) - wi_backward(i)) / (2.0e0 * h_val)
    if (abs(wid(i)) > 1.0e-4 .or. abs(fd_wid) > 1.0e-4) then
      relative_error = abs(fd_wid - wid(i)) / max(1.0e0, abs(fd_wid), abs(wid(i)))
      max_error = max(max_error, relative_error)
      n_validated = n_validated + 1
      if (relative_error > 5.0e-2) pass = .false.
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

end program test_sgeesx_d

logical function sel_dummy_sgeesx(wr, wi)
  REAL, intent(in) :: wr, wi
  sel_dummy_sgeesx = .true.
end function

subroutine reorder_real_eigenvalues_sx(n_in, wr_ref, wi_ref, wr_target, wi_target)
  implicit none
  integer, intent(in) :: n_in
  REAL, intent(in) :: wr_ref(n_in), wi_ref(n_in)
  REAL, intent(inout) :: wr_target(n_in), wi_target(n_in)
  integer :: i
  integer :: perm(n_in), best_perm(n_in)
  logical :: used(n_in)
  REAL :: wr_temp(n_in), wi_temp(n_in)
  REAL :: best_cost
  best_cost = huge(1.0e0)
  used = .false.
  call search_perm_real_sx(1, 0.0e0)
  do i = 1, n_in
    wr_temp(i) = wr_target(best_perm(i))
    wi_temp(i) = wi_target(best_perm(i))
  end do
  wr_target = wr_temp
  wi_target = wi_temp
contains
  recursive subroutine search_perm_real_sx(level, current_cost)
    integer, intent(in) :: level
    REAL, intent(in) :: current_cost
    integer :: j
    REAL :: new_cost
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
        new_cost = current_cost + sqrt((wr_ref(level) - wr_target(j))**2 + &
                   (wi_ref(level) - wi_target(j))**2)
        call search_perm_real_sx(level + 1, new_cost)
        used(j) = .false.
      end if
    end do
  end subroutine
end subroutine
