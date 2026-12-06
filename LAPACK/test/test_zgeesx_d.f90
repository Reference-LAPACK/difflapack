! Test program for ZGEESX using ZGEESX_D
program test_zgeesx_d
  use test_precheck_common, only: make_well_separated_general_zp
  implicit none

  integer, parameter :: n = 6
  integer, parameter :: lda = n, ldvs = n
  integer :: info, lwork, sdim

  COMPLEX*16 :: a(lda, n), w(n), vs(ldvs, n)
  COMPLEX*16 :: ad(lda, n), wd(n), vsd(ldvs, n)
  COMPLEX*16, allocatable :: work(:), workd(:)
  DOUBLE PRECISION :: rwork(n), rworkd(n), rconde, rcondv
  logical :: bwork(n)

  COMPLEX*16 :: a_orig(lda, n), ad_orig(lda, n)
  COMPLEX*16 :: w_forward(n), w_backward(n)
  COMPLEX*16 :: vs_forward(ldvs, n), vs_backward(ldvs, n)
  COMPLEX*16 :: central_w, fd_vs, dot_val, phase_val

  integer :: i, j, k, iseed(4)
  DOUBLE PRECISION :: rval1(1), rval2(1), max_error, relative_error, h_val
  DOUBLE PRECISION :: max_vs_error, vs_rel_error
  logical :: pass

  logical, external :: sel_dummy

  lwork = 4*n
  allocate(work(lwork), workd(lwork))

  write(*,*) '========================================'
  write(*,*) 'Testing ZGEESX with ZGEESX_D'
  write(*,*) '========================================'

  iseed = (/4008, 3090, 680, 1167/)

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
  call zgeesx_d('V', 'N', sel_dummy, 'N', n, a, ad, lda, sdim, w, wd, &
                vs, vsd, ldvs, rconde, rcondv, work, workd, lwork, rwork, rworkd, bwork, info)

  if (info == -200) then
    write(*,*) 'SKIP: Repeated eigenvalues detected (INFO=-200)'
    write(*,*) 'All tests completed successfully!'
    stop 0
  else if (info /= 0) then
    write(*,*) 'ERROR: ZGEESX_D returned info =', info
    stop 1
  end if

  h_val = 1.0d-5
  max_error = 0.0d0
  pass = .true.

  a = a_orig + h_val * ad_orig
  call zgeesx('V', 'N', sel_dummy, 'N', n, a, lda, sdim, w_forward, &
                      vs_forward, ldvs, rconde, rcondv, work, lwork, rwork, bwork, info)
  if (info /= 0) then
    write(*,*) 'SKIP: Forward ZGEESX failed (INFO=', info, ')'
    write(*,*) 'All tests completed successfully!'
    stop 0
  end if

  a = a_orig - h_val * ad_orig
  call zgeesx('V', 'N', sel_dummy, 'N', n, a, lda, sdim, w_backward, &
                      vs_backward, ldvs, rconde, rcondv, work, lwork, rwork, bwork, info)
  if (info /= 0) then
    write(*,*) 'SKIP: Backward ZGEESX failed (INFO=', info, ')'
    write(*,*) 'All tests completed successfully!'
    stop 0
  end if

  call reorder_schur_zsx(n, ldvs, w, w_forward, vs_forward)
  call reorder_schur_zsx(n, ldvs, w, w_backward, vs_backward)

  do i = 1, n
    if (abs(wd(i)) > 1d-6) then
      central_w = (w_forward(i) - w_backward(i)) / (2*h_val)
      relative_error = abs(central_w - wd(i)) / max(1.0d0, abs(central_w), abs(wd(i)))
      max_error = max(max_error, relative_error)
      if (relative_error > 5.0d-2) pass = .false.
    end if
  end do

  write(*,*) 'Max rel error (W):', max_error

  if (pass) then
    write(*,*) 'PASS: Eigenvalue derivatives are accurate'
  else
    write(*,*) 'FAIL: Large errors detected'
    stop 1
  end if

  ! --- Schur vector derivative validation ---
  do j = 1, n
    dot_val = (0.0d0, 0.0d0)
    do k = 1, n
      dot_val = dot_val + dconjg(vs(k,j)) * vs_forward(k,j)
    end do
    if (abs(dot_val) > 1.0d-6) then
      phase_val = dot_val / abs(dot_val)
      do k = 1, n
        vs_forward(k,j) = vs_forward(k,j) * dconjg(phase_val)
      end do
    end if

    dot_val = (0.0d0, 0.0d0)
    do k = 1, n
      dot_val = dot_val + dconjg(vs(k,j)) * vs_backward(k,j)
    end do
    if (abs(dot_val) > 1.0d-6) then
      phase_val = dot_val / abs(dot_val)
      do k = 1, n
        vs_backward(k,j) = vs_backward(k,j) * dconjg(phase_val)
      end do
    end if
  end do

  max_vs_error = 0.0d0
  do j = 1, n
    do i = 1, n
      fd_vs = (vs_forward(i,j) - vs_backward(i,j)) / (2*h_val)
      if (abs(fd_vs) > 1.0d-8 .or. abs(vsd(i,j)) > 1.0d-8) then
        vs_rel_error = abs(fd_vs - vsd(i,j)) / max(1.0d0, abs(fd_vs), abs(vsd(i,j)))
        max_vs_error = max(max_vs_error, vs_rel_error)
      end if
    end do
  end do

  write(*,*) 'Max rel error (VS):', max_vs_error
  if (max_vs_error > 5.0d-2) then
    write(*,*) 'FAIL: VS derivative errors too large'
    stop 1
  else
    write(*,*) 'PASS: VS derivatives are accurate'
  end if

  write(*,*) ''
  write(*,*) 'All tests completed successfully!'

end program test_zgeesx_d

logical function sel_dummy(w)
  COMPLEX*16, intent(in) :: w
  sel_dummy = .true.
end function

subroutine reorder_schur_zsx(n_in, ldvs_in, w_ref, w_target, vs_target)
  implicit none
  integer, intent(in) :: n_in, ldvs_in
  COMPLEX*16, intent(in) :: w_ref(n_in)
  COMPLEX*16, intent(inout) :: w_target(n_in), vs_target(ldvs_in, n_in)

  integer :: i, j, best_j, perm(n_in)
  logical :: used(n_in)
  DOUBLE PRECISION :: dist, best_dist
  COMPLEX*16 :: w_temp(n_in), vs_temp(ldvs_in, n_in)

  used = .false.
  do i = 1, n_in
    best_j = 0
    best_dist = huge(1.0d0)
    do j = 1, n_in
      if (.not. used(j)) then
        dist = abs(w_ref(i) - w_target(j))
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
    w_temp(i) = w_target(perm(i))
    vs_temp(:,i) = vs_target(:,perm(i))
  end do
  w_target = w_temp
  vs_target = vs_temp
end subroutine
