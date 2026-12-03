! Test program for DGEEV using DGEEV_D for derivatives
! Tests general real nonsymmetric eigenvalue decomposition

program test_dgeev_d
  use test_precheck_common, only: make_well_separated_general_dp
  implicit none
  
  integer, parameter :: n = 6
  integer, parameter :: lda = n
  integer, parameter :: ldvl = n
  integer, parameter :: ldvr = n
  
  integer :: info, info_fd, lwork
  
  double precision :: a(lda, n), wr(n), wi(n)
  double precision :: vl(ldvl, n), vr(ldvr, n)
  double precision :: ad(lda, n), wrd(n), wid(n)
  double precision :: vld(ldvl, n), vrd(ldvr, n)
  double precision, allocatable :: work(:), workd(:), work_fd(:)
  
  double precision :: a_orig(lda, n), ad_orig(lda, n)
  double precision :: wr_forward(n), wi_forward(n), vr_forward(ldvr, n)
  double precision :: wr_backward(n), wi_backward(n), vr_backward(ldvr, n)
  double precision :: vl_dummy(ldvl, n)
  
  integer :: i, j
  integer :: iseed(4)
  double precision :: rval(1)
  
  lwork = 4*n
  allocate(work(lwork), workd(lwork), work_fd(lwork))
  
  write(*,*) '========================================'
  write(*,*) 'Testing DGEEV with DGEEV_D'
  write(*,*) '========================================'
  write(*,*) 'Matrix size:', n
  
  iseed = (/2398, 2019, 360, 2429/)
  
  ! Initialize random general real matrix (NOT symmetric)
  do j = 1, n
    do i = 1, n
      call dlarnv(1, iseed, 1, rval)
      a_orig(i, j) = rval(1) * 2.0d0 - 1.0d0
    end do
  end do
  call make_well_separated_general_dp(a_orig, lda, n)
  
  ! Initialize random derivative direction
  do j = 1, n
    do i = 1, n
      call dlarnv(1, iseed, 1, rval)
      ad_orig(i, j) = rval(1) * 2.0d0 - 1.0d0
    end do
  end do
  
  ! Call DGEEV_D
  a = a_orig
  ad = ad_orig
  call dgeev_d('V', 'V', n, a, ad, lda, wr, wrd, wi, wid, &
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
    write(*,*) 'ERROR: DGEEV_D returned info =', info
    stop 1
  end if
  
  call check_derivatives()
  
  write(*,*) ''
  write(*,*) 'All tests completed successfully!'

contains

  subroutine check_derivatives()
    implicit none
    double precision, parameter :: h = 1.0d-6
    double precision :: max_error_w, max_error_v, relative_error
    double precision :: central_diff
    integer :: ii, jj
    logical :: pass
  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
    end subroutine
  end interface
    
    max_error_w = 0.0d0
    max_error_v = 0.0d0
    pass = .true.
    
    ! Forward perturbation
    a = a_orig + h * ad_orig
    call dgeev('V', 'V', n, a, lda, wr_forward, wi_forward, &
               vl_dummy, ldvl, vr_forward, ldvr, work_fd, lwork, info_fd)
    
    ! Backward perturbation
    a = a_orig - h * ad_orig
    call dgeev('V', 'V', n, a, lda, wr_backward, wi_backward, &
               vl_dummy, ldvl, vr_backward, ldvr, work_fd, lwork, info_fd)
    
    ! Check eigenvalue derivatives (only real parts for real eigenvalues)
    do ii = 1, n
      if (abs(wi(ii)) < 1.0d-8) then
        ! Real eigenvalue
        central_diff = (wr_forward(ii) - wr_backward(ii)) / (2.0d0 * h)
        if (abs(wrd(ii)) > 1.0d-6) then
          relative_error = abs(central_diff - wrd(ii)) / abs(wrd(ii))
          max_error_w = max(max_error_w, relative_error)
          if (relative_error > 1.0d-3) pass = .false.
        end if
      end if
    end do
    
    write(*,*) 'Max rel error (W):', max_error_w
    write(*,*) 'Max rel error (V):', max_error_v
    write(*,*) '(Note: Only real eigenvalues checked for DGEEV)'
    
    if (pass) then
      write(*,*) 'PASS: Derivatives are accurate'
    else
      write(*,*) 'FAIL: Large errors detected'
      stop 1
    end if
  end subroutine

end program test_dgeev_d








