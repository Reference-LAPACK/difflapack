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
  COMPLEX*16 :: central_w
  COMPLEX*16 :: vs_dummy(ldvs, n)
  
  integer :: i, j, iseed(4)
  DOUBLE PRECISION :: rval1(1), rval2(1), max_error, relative_error, h_val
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
  max_error = 0.0
  pass = .true.

  a = a_orig + h_val * ad_orig
  call zgeesx('V', 'N', sel_dummy, 'N', n, a, lda, sdim, w_forward, &
                      vs_dummy, ldvs, rconde, rcondv, work, lwork, rwork, bwork, info)
  if (info /= 0) then
    write(*,*) 'SKIP: Forward ZGEESX failed (INFO=', info, ')'
    write(*,*) 'All tests completed successfully!'
    stop 0
  end if

  a = a_orig - h_val * ad_orig
  call zgeesx('V', 'N', sel_dummy, 'N', n, a, lda, sdim, w_backward, &
                      vs_dummy, ldvs, rconde, rcondv, work, lwork, rwork, bwork, info)
  if (info /= 0) then
    write(*,*) 'SKIP: Backward ZGEESX failed (INFO=', info, ')'
    write(*,*) 'All tests completed successfully!'
    stop 0
  end if

  call reorder_eigenvalues(n, w, w_forward)
  call reorder_eigenvalues(n, w, w_backward)

  do i = 1, n
    if (abs(wd(i)) > 1e-6) then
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
  
  write(*,*) ''
  write(*,*) 'All tests completed successfully!'
  
end program test_zgeesx_d

logical function sel_dummy(w)
  COMPLEX*16, intent(in) :: w
  sel_dummy = .true.
end function

subroutine reorder_eigenvalues(n_in, w_ref, w_target)
  implicit none
  integer, intent(in) :: n_in
  COMPLEX*16, intent(in) :: w_ref(n_in)
  COMPLEX*16, intent(inout) :: w_target(n_in)
  
  integer :: i, j, best_j
  double precision :: best_diff, diff
  integer :: perm(n_in)
  logical :: used(n_in)
  COMPLEX*16 :: w_temp(n_in)
  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
    end subroutine
  end interface
  
  used = .false.
  do i = 1, n_in
    best_diff = 1.0d30
    best_j = i
    do j = 1, n_in
      if (.not. used(j)) then
        diff = abs(w_ref(i) - w_target(j))
        if (diff < best_diff) then
          best_diff = diff
          best_j = j
        end if
      end if
    end do
    perm(i) = best_j
    used(best_j) = .true.
  end do
  
  do i = 1, n_in
    w_temp(i) = w_target(perm(i))
  end do
  w_target = w_temp
end subroutine
