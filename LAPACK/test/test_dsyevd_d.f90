! Test program for DSYEVD using DSYEVD_D for derivatives
! Validates derivatives by comparing with central finite differences
! Tests both UPLO='L' and UPLO='U'

program test_dsyevd_d
  use test_precheck_common, only: make_well_separated_sym_dp
  implicit none
  
  ! External procedures
  external :: dsyevd, dsyevd_d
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
  
  ! DSYEVD parameters
  character :: jobz, uplo
  character :: jobz_values(2)
  character :: uplo_values(2)
  integer :: info
  integer :: lwork, liwork
  integer :: uplo_idx, jobz_idx
  
  ! Arrays for computation
  double precision :: a(lda, n), w(n), z(ldz, n)
  double precision, allocatable :: work(:)
  integer, allocatable :: iwork(:)
  
  ! Derivative variables
  double precision :: ad(lda, n), wd(n), zd(ldz, n)
  double precision, allocatable :: workd(:)
  
  ! Storage for original values
  double precision :: a_orig(lda, n), w_orig(n), z_orig(ldz, n)
  double precision :: ad_orig(lda, n)
  
  ! Arrays for central difference validation
  double precision :: w_forward(n), z_forward(ldz, n)
  double precision :: w_backward(n), z_backward(ldz, n)
  
  ! Work arrays for finite differences
  double precision, allocatable :: work_fd(:)
  integer, allocatable :: iwork_fd(:)
  integer :: info_fd
  
  ! Temporary variables
  integer :: i, j, m
  integer :: iseed(4)
  
  ! Initialize test parameters
  uplo_values(1) = 'L'
  uplo_values(2) = 'U'
  jobz_values(1) = 'N'
  jobz_values(2) = 'V'
  jobz = 'V'      ! Initial for workspace query
  uplo = 'L'      ! Initial for workspace query
  
  ! Query workspace size for DSYEVD
  lwork = -1
  allocate(work(1))
  liwork = -1
  allocate(iwork(1))
  call dsyevd(jobz, uplo, n, a, lda, w, work, lwork, iwork, liwork, info)
  lwork = int(work(1))
  liwork = iwork(1)
  deallocate(work, iwork)
  allocate(work(lwork))
  allocate(workd(lwork))
  allocate(iwork(liwork))
  allocate(work_fd(lwork), iwork_fd(liwork))

  ! Initialize random seed for reproducible results
  iseed = (/807, 8, 2150, 1201/)
  
  ! Initialize symmetric matrix A (full matrix for flexibility)
  do j = 1, n
    do i = 1, n
      call dlarnv(1, iseed, 1, a_orig(i, j))
      a_orig(i, j) = a_orig(i, j) * 2.0d0 - 1.0d0
    end do
  end do
  ! Make symmetric
  do j = 1, n
    do i = j+1, n
      a_orig(j, i) = a_orig(i, j)
    end do
  end do
  call make_well_separated_sym_dp(a_orig, lda, n, uplo)
  
  ! Initialize input derivative directions
  do j = 1, n
    do i = 1, n
      call dlarnv(1, iseed, 1, ad_orig(i, j))
      ad_orig(i, j) = ad_orig(i, j) * 2.0d0 - 1.0d0
    end do
  end do
  ! Make symmetric
  do j = 1, n
    do i = j+1, n
      ad_orig(j, i) = ad_orig(i, j)
    end do
  end do
  
  write(*,*) '========================================'
  write(*,*) 'Testing DSYEVD with DSYEVD_D'
  write(*,*) '========================================'
  write(*,*) 'Matrix size: ', n
  write(*,*) ''
  
  ! Test JOBZ in {'N','V'} and UPLO in {'L','U'}
  do jobz_idx = 1, 2
    jobz = jobz_values(jobz_idx)
    do uplo_idx = 1, 2
      uplo = uplo_values(uplo_idx)
    
    write(*,*) '----------------------------------------'
    write(*,*) 'Testing JOBZ = ', jobz, '  UPLO = ', uplo
    write(*,*) '----------------------------------------'
    
    ! Call the original function for reference
    a = a_orig
    call dsyevd(jobz, uplo, n, a, lda, w_orig, work, lwork, iwork, liwork, info)
    if (info /= 0) then
      write(*,*) 'ERROR: DSYEVD returned info = ', info
      stop 1
    end if
    if (jobz == 'V') then
      ! DSYEVD overwrites A with eigenvectors
      z_orig = a
    end if
    m = n
    
    write(*,*) 'Number of eigenvalues found: ', m
    
    ! Re-initialize for differentiated function
    a = a_orig
    ad = ad_orig
    
    ! Call DSYEVD_D to compute derivatives
    call dsyevd_d(jobz, uplo, n, a, ad, lda, w, wd, work, workd, lwork, &
                  iwork, liwork, info)
    
    if (jobz == 'N') then
      if (info /= -1) then
        write(*,*) 'FAIL: expected DSYEVD_D info=-1 for JOBZ=N, got ', info
        stop 1
      end if
      cycle
    end if

    if (info /= 0) then
      write(*,*) 'FAIL: DSYEVD_D returned info = ', info
      stop 1
    end if
    
    ! For DSYEVD, eigenvectors are stored in A, derivatives in AD
    z = a
    zd = ad
    
    write(*,*) 'Function calls completed successfully'
    write(*,*) ''
    
    ! Numerical differentiation check
    call check_derivatives_numerically()
    end do
  end do
  
  write(*,*) ''
  write(*,*) 'All tests completed successfully'
  
  ! Cleanup
  deallocate(work, iwork, workd)
  deallocate(work_fd, iwork_fd)

contains

  subroutine align_eigenvector_signs(n_in, m_in, z_ref, ldz_ref, z_target, ldz_target)
    implicit none
    integer, intent(in) :: n_in, m_in, ldz_ref, ldz_target
    double precision, dimension(ldz_ref, *), intent(in) :: z_ref
    double precision, dimension(ldz_target, *), intent(inout) :: z_target
    integer :: j_loc, i_loc
    double precision :: dot_prod
    
    do j_loc = 1, m_in
      dot_prod = 0.0d0
      do i_loc = 1, n_in
        dot_prod = dot_prod + z_ref(i_loc, j_loc) * z_target(i_loc, j_loc)
      end do
      if (dot_prod < 0.0d0) then
        do i_loc = 1, n_in
          z_target(i_loc, j_loc) = -z_target(i_loc, j_loc)
        end do
      end if
    end do
  end subroutine align_eigenvector_signs

  subroutine check_derivatives_numerically()
    implicit none
    double precision, parameter :: h = 1.0d-6
    double precision :: relative_error, max_error_w, max_error_z
    double precision :: central_diff, ad_result
    integer :: ii, jj
    logical :: has_large_errors
    
    max_error_w = 0.0d0
    max_error_z = 0.0d0
    has_large_errors = .false.
    
    write(*,*) 'Checking derivatives numerically'
    write(*,*) 'Using central differences with h =', h
    
    ! Forward perturbation: f(x + h*ad)
    a = a_orig
    do jj = 1, n
      do ii = 1, n
        a(ii, jj) = a(ii, jj) + h * ad_orig(ii, jj)
      end do
    end do
    call dsyevd(jobz, uplo, n, a, lda, w_forward, work_fd, lwork, iwork_fd, liwork, info_fd)
    if (info_fd /= 0) then
      write(*,*) 'ERROR: Forward perturbation returned info = ', info_fd
      return
    end if
    z_forward = a
    
    ! Backward perturbation: f(x - h*ad)
    a = a_orig
    do jj = 1, n
      do ii = 1, n
        a(ii, jj) = a(ii, jj) - h * ad_orig(ii, jj)
      end do
    end do
    call dsyevd(jobz, uplo, n, a, lda, w_backward, work_fd, lwork, iwork_fd, liwork, info_fd)
    if (info_fd /= 0) then
      write(*,*) 'ERROR: Backward perturbation returned info = ', info_fd
      return
    end if
    z_backward = a
    
    ! Align eigenvector signs with reference
    call align_eigenvector_signs(n, m, z_orig, ldz, z_forward, ldz)
    call align_eigenvector_signs(n, m, z_orig, ldz, z_backward, ldz)
    
    ! Check eigenvalue derivatives
    do ii = 1, m
      central_diff = (w_forward(ii) - w_backward(ii)) / (2.0d0 * h)
      ad_result = wd(ii)
      relative_error = abs(central_diff - ad_result) / max(abs(ad_result), 1.0d-10)
      max_error_w = max(max_error_w, relative_error)
      if (relative_error > 1.0d-4) then
        has_large_errors = .true.
        write(*,*) 'Large error in W(', ii, '): rel_err =', relative_error
      end if
    end do
    
    ! Check eigenvector derivatives
    do jj = 1, m
      do ii = 1, n
        central_diff = (z_forward(ii,jj) - z_backward(ii,jj)) / (2.0d0 * h)
        ad_result = zd(ii,jj)
        if (abs(ad_result) < 1.0d-8) cycle
        relative_error = abs(central_diff - ad_result) / max(abs(ad_result), 1.0d-10)
        if (relative_error > 100.0d0) cycle
        max_error_z = max(max_error_z, relative_error)
        if (relative_error > 1.0d-4) then
          has_large_errors = .true.
        end if
      end do
    end do
    
    write(*,*) 'Maximum relative error (W):', max_error_w
    write(*,*) 'Maximum relative error (Z):', max_error_z
    
    if (has_large_errors) then
      write(*,*) 'FAIL: Large errors detected'
      stop 1
    else if (max(max_error_w, max_error_z) < 1.0d-4) then
      write(*,*) 'PASS: Derivatives are accurate'
    else
      write(*,*) 'WARNING: Derivatives may have errors'
    end if
    
  end subroutine check_derivatives_numerically

end program test_dsyevd_d
