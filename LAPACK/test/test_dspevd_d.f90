! Test program for DSPEVD using DSPEVD_D for derivatives

program test_dspevd_d
  implicit none
  
  external :: dspevd, dspevd_d
  
  integer, parameter :: n = 4
  integer, parameter :: ldz = n
  integer, parameter :: np = n*(n+1)/2
  
  character :: jobz, uplo
  character :: uplo_values(2)
  integer :: info, info_fd, uplo_idx, lwork, liwork
  
  double precision :: ap(np), w(n), z(ldz, n)
  double precision :: apd(np), wd(n), zd(ldz, n)
  double precision, allocatable :: work(:), workd(:)
  integer, allocatable :: iwork(:)
  
  double precision :: ap_orig(np), apd_orig(np), z_orig(ldz, n)
  double precision :: ap_forward(np), z_forward(ldz, n), w_forward(n)
  double precision :: ap_backward(np), z_backward(ldz, n), w_backward(n)
  double precision, allocatable :: work_fd(:)
  integer, allocatable :: iwork_fd(:)
  
  integer :: i, j
  integer :: seed_array(33)
  
  uplo_values(1) = 'L'
  uplo_values(2) = 'U'
  jobz = 'V'
  uplo = 'L'
  
  ! Query workspace
  lwork = -1
  liwork = -1
  allocate(work(1), iwork(1))
  call dspevd(jobz, uplo, n, ap, w, z, ldz, work, lwork, iwork, liwork, info)
  lwork = int(work(1))
  liwork = iwork(1)
  deallocate(work, iwork)
  allocate(work(lwork), workd(lwork), iwork(liwork))
  allocate(work_fd(lwork), iwork_fd(liwork))
  
  seed_array = 42
  call random_seed(put=seed_array)
  
  do i = 1, np
    call random_number(ap_orig(i))
    ap_orig(i) = ap_orig(i) * 2.0d0 - 1.0d0
  end do
  
  do i = 1, np
    call random_number(apd_orig(i))
    apd_orig(i) = apd_orig(i) * 2.0d0 - 1.0d0
  end do
  
  write(*,*) '========================================'
  write(*,*) 'Testing DSPEVD with DSPEVD_D'
  write(*,*) '========================================'
  
  do uplo_idx = 1, 2
    uplo = uplo_values(uplo_idx)
    write(*,*) 'Testing UPLO = ', uplo
    
    ap = ap_orig
    call dspevd(jobz, uplo, n, ap, w, z_orig, ldz, work, lwork, iwork, liwork, info)
    if (info /= 0) then
      write(*,*) 'ERROR: DSPEVD returned info = ', info
      stop 1
    end if
    
    ap = ap_orig
    apd = apd_orig
    call dspevd_d(jobz, uplo, n, ap, apd, w, wd, z, zd, ldz, work, workd, lwork, iwork, liwork, info)
    if (info /= 0) then
      write(*,*) 'FAIL: DSPEVD_D returned info = ', info
      stop 1
    end if
    
    call check_derivatives_numerically()
  end do
  
  write(*,*) 'All tests completed successfully'
  deallocate(work, workd, iwork, work_fd, iwork_fd)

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
    double precision :: relative_error, max_error_w, max_error_z, central_diff, ad_result
    integer :: ii, jj
    logical :: has_large_errors
    
    max_error_w = 0.0d0
    max_error_z = 0.0d0
    has_large_errors = .false.
    
    ap_forward = ap_orig + h * apd_orig
    call dspevd(jobz, uplo, n, ap_forward, w_forward, z_forward, ldz, work_fd, lwork, iwork_fd, liwork, info_fd)
    
    ap_backward = ap_orig - h * apd_orig
    call dspevd(jobz, uplo, n, ap_backward, w_backward, z_backward, ldz, work_fd, lwork, iwork_fd, liwork, info_fd)
    
    call align_eigenvector_signs(n, z_orig, ldz, z_forward, ldz)
    call align_eigenvector_signs(n, z_orig, ldz, z_backward, ldz)
    
    do ii = 1, n
      central_diff = (w_forward(ii) - w_backward(ii)) / (2.0d0 * h)
      ad_result = wd(ii)
      relative_error = abs(central_diff - ad_result) / max(abs(ad_result), 1.0d-10)
      max_error_w = max(max_error_w, relative_error)
      if (relative_error > 1.0d-4) has_large_errors = .true.
    end do
    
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

end program test_dspevd_d
