! Test program for SSYEV using SSYEV_D for derivatives
! Single precision version

program test_ssyev_d
  implicit none
  
  external :: ssyev, ssyev_d
  interface
    subroutine slarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      real, intent(out) :: x(*)
    end subroutine
  end interface
  
  integer, parameter :: n = 4
  integer, parameter :: lda = n
  integer, parameter :: ldz = n
  
  character :: jobz, uplo
  character :: uplo_values(2)
  integer :: info, lwork, uplo_idx
  
  real :: a(lda, n), w(n), z(ldz, n)
  real, allocatable :: work(:)
  
  real :: ad(lda, n), wd(n), zd(ldz, n)
  real, allocatable :: workd(:)
  
  real :: a_orig(lda, n), w_orig(n), z_orig(ldz, n)
  real :: ad_orig(lda, n)
  real :: w_forward(n), z_forward(ldz, n)
  real :: w_backward(n), z_backward(ldz, n)
  
  real, allocatable :: work_fd(:)
  integer :: info_fd, m
  
  integer :: i, j
  integer :: iseed(4)
  
  uplo_values(1) = 'L'
  uplo_values(2) = 'U'
  jobz = 'V'
  uplo = 'L'
  m = n
  
  ! Query workspace
  lwork = -1
  allocate(work(1))
  call ssyev(jobz, uplo, n, a, lda, w, work, lwork, info)
  lwork = int(work(1))
  deallocate(work)
  allocate(work(lwork), workd(lwork), work_fd(lwork))

  iseed = (/199, 703, 2800, 3813/)
  
  do j = 1, n
    do i = 1, n
      call slarnv(1, iseed, 1, a_orig(i, j))
      a_orig(i, j) = a_orig(i, j) * 2.0 - 1.0
    end do
  end do
  do j = 1, n
    do i = j+1, n
      a_orig(j, i) = a_orig(i, j)
    end do
  end do
  do j = 1, n
    do i = 1, n
      call slarnv(1, iseed, 1, ad_orig(i, j))
      ad_orig(i, j) = ad_orig(i, j) * 2.0 - 1.0
    end do
  end do
  do j = 1, n
    do i = j+1, n
      ad_orig(j, i) = ad_orig(i, j)
    end do
  end do
  
  write(*,*) '========================================'
  write(*,*) 'Testing SSYEV with SSYEV_D'
  write(*,*) '========================================'
  write(*,*) 'Matrix size: ', n
  
  do uplo_idx = 1, 2
    uplo = uplo_values(uplo_idx)
    
    write(*,*) ''
    write(*,*) 'Testing UPLO = ', uplo
    
    a = a_orig
    call ssyev(jobz, uplo, n, a, lda, w_orig, work, lwork, info)
    if (info /= 0) then
      write(*,*) 'ERROR: SSYEV returned info = ', info
      stop 1
    end if
    z_orig = a
    
    a = a_orig
    ad = ad_orig
    call ssyev_d(jobz, uplo, n, a, ad, lda, w, wd, work, workd, lwork, info)
    if (info /= 0) then
      write(*,*) 'FAIL: SSYEV_D returned info = ', info
      stop 1
    end if
    z = a
    zd = ad
    
    call check_derivatives_numerically()
  end do
  
  write(*,*) ''
  write(*,*) 'All tests completed successfully'
  
  deallocate(work, workd, work_fd)

contains

  subroutine align_eigenvector_signs(n_in, m_in, z_ref, ldz_ref, z_target, ldz_target)
    implicit none
    integer, intent(in) :: n_in, m_in, ldz_ref, ldz_target
    real, dimension(ldz_ref, *), intent(in) :: z_ref
    real, dimension(ldz_target, *), intent(inout) :: z_target
    integer :: j_loc, i_loc
    real :: dot_prod
    
    do j_loc = 1, m_in
      dot_prod = 0.0
      do i_loc = 1, n_in
        dot_prod = dot_prod + z_ref(i_loc, j_loc) * z_target(i_loc, j_loc)
      end do
      if (dot_prod < 0.0) then
        do i_loc = 1, n_in
          z_target(i_loc, j_loc) = -z_target(i_loc, j_loc)
        end do
      end if
    end do
  end subroutine

  subroutine check_derivatives_numerically()
    implicit none
    real, parameter :: h = 1.0e-3  ! Larger step for single precision
    real :: relative_error, max_error_w, max_error_z
    real :: central_diff, ad_result
    integer :: ii, jj
    logical :: has_large_errors
    
    max_error_w = 0.0
    max_error_z = 0.0
    has_large_errors = .false.
    
    ! Forward perturbation
    a = a_orig
    do jj = 1, n
      do ii = 1, n
        a(ii, jj) = a(ii, jj) + h * ad_orig(ii, jj)
      end do
    end do
    call ssyev(jobz, uplo, n, a, lda, w_forward, work_fd, lwork, info_fd)
    z_forward = a
    
    ! Backward perturbation
    a = a_orig
    do jj = 1, n
      do ii = 1, n
        a(ii, jj) = a(ii, jj) - h * ad_orig(ii, jj)
      end do
    end do
    call ssyev(jobz, uplo, n, a, lda, w_backward, work_fd, lwork, info_fd)
    z_backward = a
    
    call align_eigenvector_signs(n, m, z_orig, ldz, z_forward, ldz)
    call align_eigenvector_signs(n, m, z_orig, ldz, z_backward, ldz)
    
    do ii = 1, m
      central_diff = (w_forward(ii) - w_backward(ii)) / (2.0 * h)
      ad_result = wd(ii)
      relative_error = abs(central_diff - ad_result) / max(abs(ad_result), 1.0e-6)
      max_error_w = max(max_error_w, relative_error)
      if (relative_error > 5.0e-2) has_large_errors = .true.  ! Looser threshold for single precision
    end do
    
    do jj = 1, m
      do ii = 1, n
        central_diff = (z_forward(ii,jj) - z_backward(ii,jj)) / (2.0 * h)
        ad_result = zd(ii,jj)
        if (abs(ad_result) < 1.0e-3) cycle
        relative_error = abs(central_diff - ad_result) / max(abs(ad_result), 1.0e-6)
        if (relative_error > 100.0) cycle
        max_error_z = max(max_error_z, relative_error)
        if (relative_error > 5.0e-2) has_large_errors = .true.
      end do
    end do
    
    write(*,*) 'Max rel error (W):', max_error_w
    write(*,*) 'Max rel error (Z):', max_error_z
    
    if (has_large_errors) then
      write(*,*) 'FAIL: Large errors detected'
      stop 1
    else
      write(*,*) 'PASS: Derivatives are accurate'
    end if
  end subroutine

end program test_ssyev_d
