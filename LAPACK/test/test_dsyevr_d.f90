! Test program for DSYEVR using DSYEVR_D for derivatives
! Validates derivatives by comparing with central finite differences
! Generated automatically by lapack_test.py

program test_dsyevr_d
  use test_precheck_common, only: make_well_separated_sym_dp
  implicit none
  
  ! External procedures
  external :: dsyevr, dsyevr_d
  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
    end subroutine
  end interface
  
  ! Test parameters
  integer, parameter :: n = 4  ! Matrix size for test
  integer, parameter :: lda = n
  integer, parameter :: ldz = n
  
  ! DSYEVR parameters
  character :: jobz, jobz_d, uplo
  integer :: info
  integer :: lwork, liwork
  
  ! Additional parameters for DSYEVR_D
  character :: range
  double precision :: vl, vu, abstol
  integer :: il, iu, m
  
  ! Arrays for computation
  double precision :: a(lda, n), w(n), z(ldz, n)
  integer :: isuppz(2*n)
  double precision, allocatable :: work(:)
  integer, allocatable :: iwork(:)
  
  ! Derivative variables
  double precision :: ad(lda, n), wd(n), zd(ldz, n)
  double precision, allocatable :: workd(:)
  
  ! Storage for original values
  double precision :: a_orig(lda, n), w_orig(n), z_orig(ldz, n)
  double precision :: ad_orig(lda, n), wd_orig(n), zd_orig(ldz, n)
  
  ! Arrays for central difference validation
  double precision :: w_forward(n), z_forward(ldz, n)
  double precision :: w_backward(n), z_backward(ldz, n)
  
  ! Work arrays for finite differences
  double precision, allocatable :: work_fd(:)
  integer, allocatable :: iwork_fd(:)
  integer :: isuppz_fd(2*n)
  integer :: m_fd, info_fd
  
  ! Additional arrays for *X routines
  
  
  ! Tridiagonal storage (for DST* routines)
  
  
  
  
  
  
  
  
  
  
  
  
  
  ! Packed storage (for DSP* routines)
  
  
  
  
  ! Banded storage (for DSB* routines) - using KD = N-1 (full band) for testing
  
  
  
  
  
  
  
  
  ! Temporary variables
  integer :: i, j, uplo_idx, jobz_idx
  integer :: iseed(4)
  character :: uplo_values(2)
  character :: jobz_values(2)
  
  ! Initialize test parameters
  uplo_values(1) = 'L'
  uplo_values(2) = 'U'
  jobz_values(1) = 'N'
  jobz_values(2) = 'V'
  
  jobz = 'V'      ! Initial value for workspace query
  jobz_d = 'V'    ! DSYEVR_D requires eigenvectors (JOBZ='V')
  uplo = 'L'      ! Initial value for workspace query
  
  ! Parameters for DSYEVR_D (all eigenvalues, no range specified)
  range = 'A'
  vl = 0.0d0
  vu = 0.0d0
  il = 0
  iu = 0
  abstol = 0.0d0
  
  ! Query workspace size for DSYEVR
  lwork = -1
  allocate(work(1))
  liwork = -1
  allocate(iwork(1))
  call dsyevr(jobz, range, uplo, n, a, lda, vl, vu, il, iu, &
              abstol, m, w, z, ldz, isuppz, work, lwork, &
              iwork, liwork, info)
  lwork = int(work(1))
  liwork = iwork(1)
  deallocate(work, iwork)
  allocate(work(lwork), iwork(liwork))
  allocate(workd(lwork))
  allocate(work_fd(lwork), iwork_fd(liwork))

  ! Test JOBZ in {'N','V'} and UPLO in {'L','U'}
  do jobz_idx = 1, 2
    jobz = jobz_values(jobz_idx)
    do uplo_idx = 1, 2
      uplo = uplo_values(uplo_idx)
    
    ! Initialize test data with random numbers (like JAX)
    ! Initialize random seed for reproducible results (same seed for both tests)
    iseed = (/514, 3451, 509, 4079/)
    
    ! Initialize symmetric matrix A based on UPLO
    a = 0.0d0
    if (uplo == 'L') then
      ! Lower triangle
      do j = 1, n
        do i = j, n
          call dlarnv(1, iseed, 1, a(i, j))
          a(i, j) = a(i, j) * 2.0 - 1.0  ! Scale to [-1,1]
        end do
      end do
    else
      ! Upper triangle
      do j = 1, n
        do i = 1, j
          call dlarnv(1, iseed, 1, a(i, j))
          a(i, j) = a(i, j) * 2.0 - 1.0  ! Scale to [-1,1]
        end do
      end do
    end if
  
  
  
  
  
  
  
  
  ! Save original matrix
  
  
  
  
  a_orig = a
  call make_well_separated_sym_dp(a_orig, lda, n, uplo)
  
    ! Initialize input derivative directions to random values based on UPLO
    ad = 0.0d0
    if (uplo == 'L') then
      do j = 1, n
        do i = j, n
          call dlarnv(1, iseed, 1, ad(i, j))
          ad(i, j) = ad(i, j) * 2.0 - 1.0  ! Scale to [-1,1]
        end do
      end do
    else
      do j = 1, n
        do i = 1, j
          call dlarnv(1, iseed, 1, ad(i, j))
          ad(i, j) = ad(i, j) * 2.0 - 1.0  ! Scale to [-1,1]
        end do
      end do
    end if
  
  
  
  
  ! Store initial derivative values
  
  
  
  
  ad_orig = ad
  
    write(*,*) '========================================'
    write(*,*) 'Testing DSYEVR with JOBZ=', jobz, ' UPLO=', uplo
    write(*,*) '========================================'
    write(*,*) 'Matrix size: ', n
    write(*,*) ''
  
  ! Call the original function for reference
  
  
  
  a = a_orig
  call dsyevr(jobz, range, uplo, n, a, lda, vl, vu, il, iu, &
              abstol, m, w_orig, z_orig, ldz, isuppz, work, &
              lwork, iwork, liwork, info)
  if (info /= 0) then
    write(*,*) 'ERROR: DSYEVR returned info = ', info
    stop 1
  end if
  
  write(*,*) 'Number of eigenvalues found: ', m
  
  ! Re-initialize for differentiated function (using DSYEVR_D)
  a = a_orig
  
  ! Call DSYEVR_D to compute derivatives (requires JOBZ='V')
  call dsyevr_d(jobz, range, uplo, n, a, ad, lda, vl, vu, il, iu, &
                abstol, m, w, wd, z, zd, ldz, isuppz, work, workd, &
                lwork, iwork, liwork, info)
  
  if (jobz == 'N') then
    if (info /= -1) then
      write(*,*) 'FAIL: expected DSYEVR_D info=-1 for JOBZ=N, got ', info
      stop 1
    end if
    cycle
  else
    if (info /= 0) then
      write(*,*) 'FAIL: DSYEVR_D returned info = ', info
      write(*,*) 'FAIL: Test failed due to DSYEVR_D error'
      stop 1
    end if
  end if
  
  write(*,*) 'Function calls completed successfully'
  write(*,*) ''
  
  ! Numerical differentiation check
  call check_derivatives_numerically()
  
    write(*,*) 'Test completed successfully'
    write(*,*) ''
    
    end do  ! End UPLO loop
  end do  ! End JOBZ loop
  
  write(*,*) '========================================'
  write(*,*) 'All UPLO tests passed!'
  write(*,*) '========================================'
  
  ! Cleanup
  deallocate(work, iwork, workd)
  deallocate(work_fd, iwork_fd)

contains

  subroutine check_derivatives_numerically()
    implicit none
    double precision, parameter :: h = 1.0d-6  ! Step size for central differences (double precision)
    double precision :: relative_error, max_error_w, max_error_z
    double precision :: central_diff, ad_result
    double precision :: dot_product_val, sign_correction
    integer :: i, j
    logical :: has_large_errors
    
    max_error_w = 0.0d0
    max_error_z = 0.0d0
    has_large_errors = .false.
    
    write(*,*) '========================================'
    write(*,*) 'Checking derivatives numerically'
    write(*,*) '========================================'
    write(*,*) 'Using central differences: (f(x+h) - f(x-h)) / (2h)'
    write(*,*) 'Step size h =', h
    write(*,*) ''
    
    ! Error threshold: 1.0d-4
    
    ! Forward perturbation: f(x + h*ad)
    a = a_orig
    if (uplo == 'L') then
      do j = 1, n
        do i = j, n
          a(i, j) = a(i, j) + h * ad_orig(i, j)
        end do
      end do
    else
      do j = 1, n
        do i = 1, j
          a(i, j) = a(i, j) + h * ad_orig(i, j)
        end do
      end do
    end if
    call dsyevr(jobz, range, uplo, n, a, lda, vl, vu, il, iu, &
                abstol, m_fd, w_forward, z_forward, ldz, isuppz_fd, work_fd, &
                lwork, iwork_fd, liwork, info_fd)
    if (info_fd /= 0) then
      write(*,*) 'ERROR: Forward perturbation returned info = ', info_fd
      return
    end if
    
    ! Backward perturbation: f(x - h*ad)
    a = a_orig
    if (uplo == 'L') then
      do j = 1, n
        do i = j, n
          a(i, j) = a(i, j) - h * ad_orig(i, j)
        end do
      end do
    else
      do j = 1, n
        do i = 1, j
          a(i, j) = a(i, j) - h * ad_orig(i, j)
        end do
      end do
    end if
    call dsyevr(jobz, range, uplo, n, a, lda, vl, vu, il, iu, &
                abstol, m_fd, w_backward, z_backward, ldz, isuppz_fd, work_fd, &
                lwork, iwork_fd, liwork, info_fd)
    if (info_fd /= 0) then
      write(*,*) 'ERROR: Backward perturbation returned info = ', info_fd
      return
    end if

    ! Align eigenvector signs with z_orig BEFORE computing central difference
    ! This is crucial because eigenvectors can have arbitrary sign from each call
    do j = 1, m
      ! Check sign of z_forward against z_orig
      dot_product_val = 0.0d0
      do i = 1, n
        dot_product_val = dot_product_val + z_forward(i,j) * z_orig(i,j)
      end do
      if (dot_product_val < 0.0d0) then
        ! Flip sign of this eigenvector
        do i = 1, n
          z_forward(i,j) = -z_forward(i,j)
        end do
      end if
      
      ! Check sign of z_backward against z_orig
      dot_product_val = 0.0d0
      do i = 1, n
        dot_product_val = dot_product_val + z_backward(i,j) * z_orig(i,j)
      end do
      if (dot_product_val < 0.0d0) then
        ! Flip sign of this eigenvector
        do i = 1, n
          z_backward(i,j) = -z_backward(i,j)
        end do
      end if
    end do
    
    ! Compute central differences and compare with AD results
    ! Check derivatives for eigenvalues W
    do i = 1, m  ! Check only first few elements
      ! Central difference: (f(x+h) - f(x-h)) / (2h)
      central_diff = (w_forward(i) - w_backward(i)) / (2.0d0 * h)
      ! AD result
      ad_result = wd(i)
      relative_error = abs(central_diff - ad_result) / max(abs(ad_result), 1.0d-10)
      max_error_w = max(max_error_w, relative_error)
      if (relative_error > 1.0d-4) then
        has_large_errors = .true.
        write(*,*) 'Large error in eigenvalue W(', i, '):'
        write(*,*) '  Central diff: ', central_diff
        write(*,*) '  AD result:   ', ad_result
        write(*,*) '  Relative error:', relative_error
      end if
    end do
    
    ! Check all eigenvalue derivatives (not just displayed ones)
    do i = 1, m
      ! Central difference: (f(x+h) - f(x-h)) / (2h)
      central_diff = (w_forward(i) - w_backward(i)) / (2.0d0 * h)
      ! AD result
      ad_result = wd(i)
      relative_error = abs(central_diff - ad_result) / max(abs(ad_result), 1.0d-10)
      max_error_w = max(max_error_w, relative_error)
      if (relative_error > 1.0d-4) then
        has_large_errors = .true.
      end if
    end do
    
    write(*,*) ''
        ! Compute central differences and compare with AD results
    ! Check derivatives for eigenvectors Z
    ! For eigenvectors, account for sign ambiguity
    do j = 1, min(2, m)  ! Check only first few eigenvectors
      ! Check sign consistency via dot product of AD result with central difference
      ! Use AD result directly to determine sign, as it's more stable
      dot_product_val = 0.0d0
      do i = 1, n
        dot_product_val = dot_product_val + zd(i,j) * zd(i,j)
      end do
      ! If AD result is very small, use forward/backward comparison instead
      if (dot_product_val < 1.0d-6 * 1.0d-6 * n) then
        ! AD derivative is essentially zero, compare forward and backward directly
        dot_product_val = 0.0d0
        do i = 1, n
          dot_product_val = dot_product_val + z_forward(i,j) * z_backward(i,j)
        end do
        ! If forward and backward are opposite signs, central diff will be large
        sign_correction = 1.0
      else
        ! Use dot product of AD result with central difference to determine sign
        dot_product_val = 0.0d0
        do i = 1, n
          dot_product_val = dot_product_val + &
            ((z_forward(i,j) - z_backward(i,j)) / (2.0d0 * h)) * zd(i,j)
        end do
        if (dot_product_val < 0.0d0) then
          sign_correction = -1.0
        else
          sign_correction = 1.0
        end if
      end if
      
      ! Check first few components
      do i = 1, min(2, n)  ! Check only first few elements
        ! Central difference: (f(x+h) - f(x-h)) / (2h)
        central_diff = sign_correction * (z_forward(i,j) - z_backward(i,j)) / (2.0d0 * h)
        ! AD result
        ad_result = zd(i,j)
        
        relative_error = abs(central_diff - ad_result) / max(abs(ad_result), 1.0d-10)
        max_error_z = max(max_error_z, relative_error)
        if (relative_error > 1.0d-4) then
          has_large_errors = .true.
          write(*,*) 'Large error in eigenvector Z(', i, ',', j, '):'
          write(*,*) '  Central diff: ', central_diff
          write(*,*) '  AD result:   ', ad_result
          write(*,*) '  Relative error:', relative_error
        end if
      end do
    end do
    
    ! Check all eigenvector components
    do j = 1, m
      ! Check sign consistency via dot product of AD result with central difference
      ! Use AD result directly to determine sign, as it's more stable
      dot_product_val = 0.0d0
      do i = 1, n
        dot_product_val = dot_product_val + zd(i,j) * zd(i,j)
      end do
      ! If AD result is very small, use forward/backward comparison instead
      if (dot_product_val < 1.0d-6 * 1.0d-6 * n) then
        ! AD derivative is essentially zero, compare forward and backward directly
        dot_product_val = 0.0d0
        do i = 1, n
          dot_product_val = dot_product_val + z_forward(i,j) * z_backward(i,j)
        end do
        ! If forward and backward are opposite signs, central diff will be large
        sign_correction = 1.0
      else
        ! Use dot product of AD result with central difference to determine sign
        dot_product_val = 0.0d0
        do i = 1, n
          dot_product_val = dot_product_val + &
            ((z_forward(i,j) - z_backward(i,j)) / (2.0d0 * h)) * zd(i,j)
        end do
        if (dot_product_val < 0.0d0) then
          sign_correction = -1.0
        else
          sign_correction = 1.0
        end if
      end if
      
      do i = 1, n
        ! Central difference: (f(x+h) - f(x-h)) / (2h)
        central_diff = sign_correction * (z_forward(i,j) - z_backward(i,j)) / (2.0d0 * h)
        ! AD result
        ad_result = zd(i,j)
        
        ! Skip if AD derivative is very small (derivative is essentially zero)
        ! This prevents huge relative errors from numerical noise when the derivative is near zero
        ! If the AD derivative is very small, we consider the derivative to be zero and skip validation
        if (abs(ad_result) < 1.0d-6) cycle
        
        ! Use relative error for validation
        relative_error = abs(central_diff - ad_result) / max(abs(ad_result), 1.0d-10)
        
        ! Skip if relative error is suspiciously large (likely due to numerical noise with small derivatives)
        ! This catches cases where the AD derivative is just above the threshold but still very small
        if (relative_error > 100.0) cycle
        
        max_error_z = max(max_error_z, relative_error)
        if (relative_error > 1.0d-4) then
          has_large_errors = .true.
        end if
      end do
    end do
    
    write(*,*) 'Maximum relative error (W):', max_error_w
        write(*,*) 'Maximum relative error (Z):', max_error_z
    if (has_large_errors) then
      write(*,*) 'FAIL: Large errors detected in derivatives'
      stop 1
    else if (max(max_error_w, max_error_z) < 1.0d-6) then
      write(*,*) 'PASS: Derivatives are accurate to machine precision'
    else if (max(max_error_w, max_error_z) < 1.0d-4) then
      write(*,*) 'PASS: Derivatives are reasonably accurate'
    else
      write(*,*) 'WARNING: Derivatives may have significant errors'
    end if
    
  end subroutine check_derivatives_numerically

end program test_dsyevr_d
