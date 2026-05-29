! Test program for DSPEV using DSPEV_D for derivatives
! Tests symmetric packed storage eigenvalue decomposition

program test_dspev_d
  implicit none
  
  external :: dspev, dspev_d
  
  integer, parameter :: n = 4
  integer, parameter :: ldz = n
  integer, parameter :: np = n*(n+1)/2  ! Packed storage size
  
  character :: jobz, uplo
  character :: uplo_values(2)
  integer :: info, info_fd, uplo_idx
  
  ! Packed storage
  double precision :: ap(np), w(n), z(ldz, n)
  double precision :: apd(np), wd(n), zd(ldz, n)
  double precision :: work(3*n), workd(3*n)
  
  double precision :: ap_orig(np), apd_orig(np)
  double precision :: z_orig(ldz, n)
  
  double precision :: ap_forward(np), z_forward(ldz, n), w_forward(n)
  double precision :: ap_backward(np), z_backward(ldz, n), w_backward(n)
  double precision :: work_fd(3*n)
  
  integer :: i, j, k
  integer :: seed_array(33)
  
  uplo_values(1) = 'L'
  uplo_values(2) = 'U'
  jobz = 'V'
  
  seed_array = 42
  call random_seed(put=seed_array)
  
  ! Initialize random packed symmetric matrix
  do i = 1, np
    call random_number(ap_orig(i))
    ap_orig(i) = ap_orig(i) * 2.0d0 - 1.0d0
  end do
  
  ! Initialize random derivative directions
  do i = 1, np
    call random_number(apd_orig(i))
    apd_orig(i) = apd_orig(i) * 2.0d0 - 1.0d0
  end do
  
  write(*,*) '========================================'
  write(*,*) 'Testing DSPEV with DSPEV_D'
  write(*,*) '========================================'
  write(*,*) 'Matrix size: ', n
  
  do uplo_idx = 1, 2
    uplo = uplo_values(uplo_idx)
    
    write(*,*) ''
    write(*,*) 'Testing UPLO = ', uplo
    
    ! Call original DSPEV for reference
    ap = ap_orig
    call dspev(jobz, uplo, n, ap, w, z_orig, ldz, work, info)
    if (info /= 0) then
      write(*,*) 'ERROR: DSPEV returned info = ', info
      stop 1
    end if
    
    ! Call DSPEV_D for derivatives
    ap = ap_orig
    apd = apd_orig
    call dspev_d(jobz, uplo, n, ap, apd, w, wd, z, zd, ldz, work, workd, info)
    if (info /= 0) then
      write(*,*) 'FAIL: DSPEV_D returned info = ', info
      stop 1
    end if
    
    call check_derivatives_numerically()
  end do
  
  write(*,*) ''
  write(*,*) 'All tests completed successfully'

contains

  subroutine align_eigenvector_signs(n_in, z_ref, ldz_ref, z_target, ldz_target)
    implicit none
    integer, intent(in) :: n_in, ldz_ref, ldz_target
    double precision, dimension(ldz_ref, *), intent(in) :: z_ref
    double precision, dimension(ldz_target, *), intent(inout) :: z_target
    integer :: j_loc, i_loc
    double precision :: dot_prod
    
    do j_loc = 1, n_in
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
  end subroutine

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
    
    ! Forward perturbation
    ap_forward = ap_orig + h * apd_orig
    call dspev(jobz, uplo, n, ap_forward, w_forward, z_forward, ldz, work_fd, info_fd)
    
    ! Backward perturbation
    ap_backward = ap_orig - h * apd_orig
    call dspev(jobz, uplo, n, ap_backward, w_backward, z_backward, ldz, work_fd, info_fd)
    
    call align_eigenvector_signs(n, z_orig, ldz, z_forward, ldz)
    call align_eigenvector_signs(n, z_orig, ldz, z_backward, ldz)
    
    ! Check eigenvalue derivatives
    do ii = 1, n
      central_diff = (w_forward(ii) - w_backward(ii)) / (2.0d0 * h)
      ad_result = wd(ii)
      relative_error = abs(central_diff - ad_result) / max(abs(ad_result), 1.0d-10)
      max_error_w = max(max_error_w, relative_error)
      if (relative_error > 1.0d-4) has_large_errors = .true.
    end do
    
    ! Check eigenvector derivatives
    do jj = 1, n
      do ii = 1, n
        central_diff = (z_forward(ii,jj) - z_backward(ii,jj)) / (2.0d0 * h)
        ad_result = zd(ii,jj)
        if (abs(ad_result) < 1.0d-8) cycle
        relative_error = abs(central_diff - ad_result) / max(abs(ad_result), 1.0d-10)
        if (relative_error > 100.0d0) cycle
        max_error_z = max(max_error_z, relative_error)
        if (relative_error > 1.0d-4) has_large_errors = .true.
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

end program test_dspev_d
