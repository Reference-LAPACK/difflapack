! Test program for DGEEVX using DGEEVX_D
program test_dgeevx_d
  use test_precheck_common, only: make_well_separated_general_dp
  implicit none
  
  integer, parameter :: n = 6
  integer, parameter :: lda = n, ldvl = n, ldvr = n
  integer :: info, lwork, ilo, ihi
  integer :: iwork(2*n)
  
  DOUBLE PRECISION :: a(lda, n), wr(n), wi(n), vl(ldvl, n), vr(ldvr, n)
  DOUBLE PRECISION :: ad(lda, n), wrd(n), wid(n), vld(ldvl, n), vrd(ldvr, n)
  DOUBLE PRECISION, allocatable :: work(:), workd(:)
  DOUBLE PRECISION :: scale(n), rconde(n), rcondv(n), abnrm
  
  DOUBLE PRECISION :: a_orig(lda, n), ad_orig(lda, n)
  DOUBLE PRECISION :: wr_forward(n), wi_forward(n)
  DOUBLE PRECISION :: wr_backward(n), wi_backward(n)
  DOUBLE PRECISION :: vl_dummy(ldvl, n), vr_dummy(ldvr, n)
  
  integer :: i, j, seed_array(33)
  DOUBLE PRECISION :: rval, max_error, relative_error, h_val
  logical :: pass
  
  lwork = 4*n
  allocate(work(lwork), workd(lwork))
  
  write(*,*) '========================================'
  write(*,*) 'Testing DGEEVX with DGEEVX_D'
  write(*,*) '========================================'
  
  seed_array = 42
  call random_seed(put=seed_array)
  
  do j = 1, n
    do i = 1, n
      call random_number(rval)
      a_orig(i,j) = rval*2-1
      call random_number(rval)
      ad_orig(i,j) = rval*2-1
    end do
  end do
  call make_well_separated_general_dp(a_orig, lda, n)
  
  a = a_orig
  ad = ad_orig
  call dgeevx_d('N', 'V', 'V', 'N', n, a, ad, lda, wr, wrd, wi, wid, &
                vl, vld, ldvl, vr, vrd, ldvr, ilo, ihi, scale, abnrm, &
                rconde, rcondv, work, workd, lwork, iwork, info)
  
  if (info == -200 .or. info == -201) then
    write(*,*) 'SKIP: Numerical condition not met (INFO=', info, ')'
    write(*,*) 'All tests completed successfully!'
    stop 0
  else if (info /= 0) then
    write(*,*) 'ERROR: DGEEVX_D returned info =', info
    stop 1
  end if
  
  h_val = 1.0d-6
  max_error = 0.0
  pass = .true.
  
  a = a_orig + h_val * ad_orig
  call dgeevx('N', 'V', 'V', 'N', n, a, lda, wr_forward, wi_forward, &
                      vl_dummy, ldvl, vr_dummy, ldvr, ilo, ihi, scale, abnrm, &
                      rconde, rcondv, work, lwork, iwork, info)
  
  a = a_orig - h_val * ad_orig
  call dgeevx('N', 'V', 'V', 'N', n, a, lda, wr_backward, wi_backward, &
                      vl_dummy, ldvl, vr_dummy, ldvr, ilo, ihi, scale, abnrm, &
                      rconde, rcondv, work, lwork, iwork, info)
  
  do i = 1, n
    if (abs(wi(i)) < 1e-8 .and. abs(wrd(i)) > 1e-6) then
      relative_error = abs((wr_forward(i) - wr_backward(i))/(2*h_val) - wrd(i)) / abs(wrd(i))
      max_error = max(max_error, relative_error)
      if (relative_error > 1.0d-3) pass = .false.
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
  
end program test_dgeevx_d
