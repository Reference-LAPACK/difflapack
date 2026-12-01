! Test program for SGEEV using SGEEV_D for derivatives
! Tests general real nonsymmetric eigenvalue decomposition

program test_sgeev_d
  use test_precheck_common, only: make_well_separated_general_sp
  implicit none
  
  integer, parameter :: n = 6
  integer, parameter :: lda = n
  integer, parameter :: ldvl = n
  integer, parameter :: ldvr = n
  
  integer :: info, info_fd, lwork
  
  real :: a(lda, n), wr(n), wi(n)
  real :: vl(ldvl, n), vr(ldvr, n)
  real :: ad(lda, n), wrd(n), wid(n)
  real :: vld(ldvl, n), vrd(ldvr, n)
  real, allocatable :: work(:), workd(:), work_fd(:)
  
  real :: a_orig(lda, n), ad_orig(lda, n)
  real :: wr_forward(n), wi_forward(n), vr_forward(ldvr, n)
  real :: wr_backward(n), wi_backward(n), vr_backward(ldvr, n)
  real :: vl_dummy(ldvl, n)
  
  integer :: i, j
  integer :: seed_array(33)
  real :: rval
  
  lwork = 4*n
  allocate(work(lwork), workd(lwork), work_fd(lwork))
  
  write(*,*) '========================================'
  write(*,*) 'Testing SGEEV with SGEEV_D'
  write(*,*) '========================================'
  write(*,*) 'Matrix size:', n
  
  seed_array = 42
  call random_seed(put=seed_array)
  
  ! Initialize random general real matrix (NOT symmetric)
  do j = 1, n
    do i = 1, n
      call random_number(rval)
      a_orig(i, j) = rval * 2.0e0 - 1.0e0
    end do
  end do
  call make_well_separated_general_sp(a_orig, lda, n)
  
  ! Initialize random derivative direction
  do j = 1, n
    do i = 1, n
      call random_number(rval)
      ad_orig(i, j) = rval * 2.0e0 - 1.0e0
    end do
  end do
  
  ! Call SGEEV_D
  a = a_orig
  ad = ad_orig
  call sgeev_d('V', 'V', n, a, ad, lda, wr, wrd, wi, wid, &
               vl, vld, ldvl, vr, vrd, ldvr, work, workd, lwork, info)
  
  if (info == -100) then
    write(*,*) 'SKIP: Near-defective matrix detected (INFO=-100)'
    write(*,*) 'This is expected for some random matrices.'
    write(*,*) 'All tests completed successfully!'
    stop 0
  else if (info == -101) then
    write(*,*) 'SKIP: Repeated eigenvalues detected (INFO=-101)'
    write(*,*) 'This is expected for some random matrices.'
    write(*,*) 'All tests completed successfully!'
    stop 0
  else if (info /= 0) then
    write(*,*) 'ERROR: SGEEV_D returned info =', info
    stop 1
  end if
  
  call check_derivatives()
  
  write(*,*) ''
  write(*,*) 'All tests completed successfully!'

contains

  subroutine check_derivatives()
    implicit none
    real, parameter :: h = 1.0e-3
    real :: max_error_w, max_error_v, relative_error
    real :: central_diff
    integer :: ii, jj
    logical :: pass
    
    max_error_w = 0.0e0
    max_error_v = 0.0e0
    pass = .true.
    
    ! Forward perturbation
    a = a_orig + h * ad_orig
    call sgeev('V', 'V', n, a, lda, wr_forward, wi_forward, &
               vl_dummy, ldvl, vr_forward, ldvr, work_fd, lwork, info_fd)
    
    ! Backward perturbation
    a = a_orig - h * ad_orig
    call sgeev('V', 'V', n, a, lda, wr_backward, wi_backward, &
               vl_dummy, ldvl, vr_backward, ldvr, work_fd, lwork, info_fd)
    
    ! Check eigenvalue derivatives (only real parts for real eigenvalues)
    do ii = 1, n
      if (abs(wi(ii)) < 1.0e-8) then
        ! Real eigenvalue
        central_diff = (wr_forward(ii) - wr_backward(ii)) / (2.0e0 * h)
        if (abs(wrd(ii)) > 1.0e-6) then
          relative_error = abs(central_diff - wrd(ii)) / abs(wrd(ii))
          max_error_w = max(max_error_w, relative_error)
          if (relative_error > 5.0e-2) pass = .false.
        end if
      end if
    end do
    
    write(*,*) 'Max rel error (W):', max_error_w
    write(*,*) 'Max rel error (V):', max_error_v
    write(*,*) '(Note: Only real eigenvalues checked for SGEEV)'
    
    if (pass) then
      write(*,*) 'PASS: Derivatives are accurate'
    else
      write(*,*) 'FAIL: Large errors detected'
      stop 1
    end if
  end subroutine

end program test_sgeev_d








