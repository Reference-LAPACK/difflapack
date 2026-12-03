! Test program for DSTERF using DSTERF_D for derivatives
! DSTERF computes eigenvalues only (no eigenvectors)

program test_dsterf_d
  use test_precheck_common, only: make_well_separated_tridiag_dp
  implicit none
  
  external :: dsterf, dsterf_d
  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
    end subroutine
  end interface
  
  integer, parameter :: n = 4
  
  integer :: info, info_fd
  
  double precision :: d(n), e(n-1)
  double precision :: dd(n), ed(n-1)
  
  double precision :: d_orig(n), e_orig(n-1)
  double precision :: dd_orig(n), ed_orig(n-1)
  
  double precision :: d_forward(n), e_forward(n-1)
  double precision :: d_backward(n), e_backward(n-1)
  
  integer :: i
  integer :: iseed(4)
  
  iseed = (/3932, 422, 3558, 3099/)
  
  ! Initialize random tridiagonal matrix
  do i = 1, n
    call dlarnv(1, iseed, 1, d_orig(i))
    d_orig(i) = d_orig(i) * 2.0d0 - 1.0d0
  end do
  do i = 1, n-1
    call dlarnv(1, iseed, 1, e_orig(i))
    e_orig(i) = e_orig(i) * 2.0d0 - 1.0d0
  end do
  call make_well_separated_tridiag_dp(d_orig, e_orig, n)
  
  ! Initialize random perturbation direction
  do i = 1, n
    call dlarnv(1, iseed, 1, dd_orig(i))
    dd_orig(i) = dd_orig(i) * 2.0d0 - 1.0d0
  end do
  do i = 1, n-1
    call dlarnv(1, iseed, 1, ed_orig(i))
    ed_orig(i) = ed_orig(i) * 2.0d0 - 1.0d0
  end do
  
  write(*,*) '========================================'
  write(*,*) 'Testing DSTERF with DSTERF_D'
  write(*,*) '(Eigenvalues only - no eigenvectors)'
  write(*,*) '========================================'
  
  ! Call DSTERF_D
  d = d_orig
  e = e_orig
  dd = dd_orig
  ed = ed_orig
  call dsterf_d(n, d, dd, e, ed, info)
  if (info /= 0) then
    write(*,*) 'FAIL: DSTERF_D returned info = ', info
    stop 1
  end if
  
  call check_derivatives_numerically()
  
  write(*,*) 'Test completed successfully'

contains

  subroutine check_derivatives_numerically()
    implicit none
    double precision, parameter :: h = 1.0d-6
    double precision :: relative_error, max_error_w, central_diff, ad_result
    integer :: ii
    logical :: has_large_errors
    
    max_error_w = 0.0d0
    has_large_errors = .false.
    
    ! Forward perturbation
    d_forward = d_orig + h * dd_orig
    e_forward = e_orig + h * ed_orig
    call dsterf(n, d_forward, e_forward, info_fd)
    
    ! Backward perturbation
    d_backward = d_orig - h * dd_orig
    e_backward = e_orig - h * ed_orig
    call dsterf(n, d_backward, e_backward, info_fd)
    
    ! Note: DSTERF sorts eigenvalues, so d_forward and d_backward contain sorted eigenvalues
    ! Compare with dd which contains the derivatives
    
    write(*,*) ''
    write(*,*) 'Eigenvalue derivative comparison:'
    do ii = 1, n
      central_diff = (d_forward(ii) - d_backward(ii)) / (2.0d0 * h)
      ad_result = dd(ii)
      relative_error = abs(central_diff - ad_result) / max(abs(ad_result), 1.0d-10)
      max_error_w = max(max_error_w, relative_error)
      if (relative_error > 1.0d-4) has_large_errors = .true.
    end do
    
    write(*,*) 'Max rel error (eigenvalues):', max_error_w
    
    if (has_large_errors) then
      write(*,*) 'FAIL: Large errors detected'
      stop 1
    else
      write(*,*) 'PASS: Derivatives are accurate'
    end if
  end subroutine

end program test_dsterf_d
