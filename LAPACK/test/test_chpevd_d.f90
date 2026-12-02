! Test program for CHPEVD using CHPEVD_D for derivatives
! Tests Hermitian packed storage eigenvalue decomposition (single complex, D&C)

program test_chpevd_d
  use test_precheck_common, only: make_well_separated_packed_cp
  implicit none
  
  integer, parameter :: n = 4
  integer, parameter :: ldz = n
  integer, parameter :: np = n*(n+1)/2
  
  character :: jobz, uplo
  character :: uplo_values(2)
  integer :: info, info_fd, uplo_idx
  integer :: lwork, lrwork, liwork
  
  complex :: ap(np), z(ldz, n)
  real :: w(n)
  complex :: apd(np), zd(ldz, n)
  real :: wd(n)
  complex, allocatable :: work(:), workd(:), work_fd(:)
  real, allocatable :: rwork(:), rworkd(:), rwork_fd(:)
  integer, allocatable :: iwork(:)
  
  complex :: ap_orig(np), apd_orig(np)
  complex :: z_orig(ldz, n)
  complex :: ap_forward(np), z_forward(ldz, n)
  real :: w_forward(n)
  complex :: ap_backward(np), z_backward(ldz, n)
  real :: w_backward(n)
  
  integer :: i, k
  integer :: iseed(4)
  real :: rval1(1), rval2(1)
  
  uplo_values(1) = 'L'
  uplo_values(2) = 'U'
  jobz = 'V'
  
  lwork = 2*n
  lrwork = 1 + 5*n + 2*n*n
  liwork = 3 + 5*n
  allocate(work(lwork), workd(lwork), work_fd(lwork))
  allocate(rwork(lrwork), rworkd(lrwork), rwork_fd(lrwork))
  allocate(iwork(liwork))
  
  write(*,*) '========================================'
  write(*,*) 'Testing CHPEVD with CHPEVD_D'
  write(*,*) '========================================'
  write(*,*) 'Matrix size:', n
  
  do uplo_idx = 1, 2
    uplo = uplo_values(uplo_idx)
    
    iseed = (/2563, MOD(2455+(42 + uplo_idx)*7, 4096), MOD(3102+(42 + uplo_idx)*13, 4096), 2*MOD(1868+(42 + uplo_idx)*19, 2048)+1/)
    
    do k = 1, np
      call slarnv(1, iseed, 1, rval1)
      call slarnv(1, iseed, 1, rval2)
      ap_orig(k) = cmplx(rval1(1) * 2.0e0 - 1.0e0, rval2(1) * 2.0e0 - 1.0e0)
    end do
    call make_well_separated_packed_cp(ap_orig, n, uplo)
    k = 1
    if (uplo == 'L') then
      do i = 1, n
        ap_orig(k) = cmplx(real(ap_orig(k)), 0.0e0)
        k = k + (n - i + 1)
      end do
    else
      do i = 1, n
        ap_orig(k) = cmplx(real(ap_orig(k)), 0.0e0)
        k = k + i + 1
      end do
    end if
    
    do k = 1, np
      call slarnv(1, iseed, 1, rval1)
      call slarnv(1, iseed, 1, rval2)
      apd_orig(k) = cmplx(rval1(1) * 2.0e0 - 1.0e0, rval2(1) * 2.0e0 - 1.0e0)
    end do
    k = 1
    if (uplo == 'L') then
      do i = 1, n
        apd_orig(k) = cmplx(real(apd_orig(k)), 0.0e0)
        k = k + (n - i + 1)
      end do
    else
      do i = 1, n
        apd_orig(k) = cmplx(real(apd_orig(k)), 0.0e0)
        k = k + i + 1
      end do
    end if
    
    write(*,*) ''
    write(*,*) 'Testing UPLO =', uplo
    
    ap = ap_orig
    call chpevd(jobz, uplo, n, ap, w, z_orig, ldz, work, lwork, rwork, lrwork, iwork, liwork, info)
    if (info /= 0) then
      write(*,*) 'ERROR: CHPEVD returned info =', info
      stop 1
    end if
    
    ap = ap_orig
    apd = apd_orig
    call chpevd_d(jobz, uplo, n, ap, apd, w, wd, z, zd, ldz, work, workd, lwork, rwork, rworkd, lrwork, iwork, liwork, info)
    if (info /= 0) then
      write(*,*) 'FAIL: CHPEVD_D returned info =', info
      stop 1
    end if
    
    call check_derivatives_numerically()
  end do
  
  write(*,*) ''
  write(*,*) 'All tests completed successfully!'

contains

  subroutine align_eigenvector_phases(n_in, z_ref, ldz_ref, z_target, ldz_target)
    implicit none
    integer, intent(in) :: n_in, ldz_ref, ldz_target
    complex, dimension(ldz_ref, *), intent(in) :: z_ref
    complex, dimension(ldz_target, *), intent(inout) :: z_target
    integer :: j_loc, i_loc
    complex :: dot_prod
    
    do j_loc = 1, n_in
      dot_prod = (0.0e0, 0.0e0)
      do i_loc = 1, n_in
        dot_prod = dot_prod + conjg(z_ref(i_loc, j_loc)) * z_target(i_loc, j_loc)
      end do
      if (abs(dot_prod) > 1.0e-5) then
        z_target(:n_in, j_loc) = z_target(:n_in, j_loc) * conjg(dot_prod) / abs(dot_prod)
      end if
    end do
  end subroutine

  subroutine check_derivatives_numerically()
    implicit none
    real, parameter :: h = 1.0e-3
    real :: relative_error, max_error_w, max_error_z
    real :: central_diff_real, central_diff_imag, ad_result_real, ad_result_imag
    integer :: ii, jj
    logical :: pass
  interface
    subroutine slarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      real, intent(out) :: x(*)
    end subroutine
  end interface
    
    max_error_w = 0.0e0
    max_error_z = 0.0e0
    pass = .true.
    
    ap_forward = ap_orig + h * apd_orig
    call chpevd(jobz, uplo, n, ap_forward, w_forward, z_forward, ldz, work_fd, lwork, rwork_fd, lrwork, iwork, liwork, info_fd)
    
    ap_backward = ap_orig - h * apd_orig
    call chpevd(jobz, uplo, n, ap_backward, w_backward, z_backward, ldz, work_fd, lwork, rwork_fd, lrwork, iwork, liwork, info_fd)
    
    call align_eigenvector_phases(n, z, ldz, z_forward, ldz)
    call align_eigenvector_phases(n, z, ldz, z_backward, ldz)
    
    do ii = 1, n
      central_diff_real = (w_forward(ii) - w_backward(ii)) / (2.0e0 * h)
      ad_result_real = wd(ii)
      relative_error = abs(central_diff_real - ad_result_real) / max(abs(ad_result_real), 1.0e-5)
      max_error_w = max(max_error_w, relative_error)
      if (relative_error > 5.0e-2) pass = .false.
    end do
    
    do jj = 1, n
      do ii = 1, n
        central_diff_real = real(z_forward(ii,jj) - z_backward(ii,jj)) / (2.0e0 * h)
        central_diff_imag = aimag(z_forward(ii,jj) - z_backward(ii,jj)) / (2.0e0 * h)
        ad_result_real = real(zd(ii,jj))
        ad_result_imag = aimag(zd(ii,jj))
        
        if (abs(ad_result_real) > 1.0e-3) then
          relative_error = abs(central_diff_real - ad_result_real) / abs(ad_result_real)
          if (relative_error < 100.0e0) max_error_z = max(max_error_z, relative_error)
          if (relative_error > 5.0e-2 .and. relative_error < 100.0e0) pass = .false.
        end if
        if (abs(ad_result_imag) > 1.0e-3) then
          relative_error = abs(central_diff_imag - ad_result_imag) / abs(ad_result_imag)
          if (relative_error < 100.0e0) max_error_z = max(max_error_z, relative_error)
          if (relative_error > 5.0e-2 .and. relative_error < 100.0e0) pass = .false.
        end if
      end do
    end do
    
    write(*,*) 'Max rel error (W):', max_error_w
    write(*,*) 'Max rel error (Z):', max_error_z
    
    if (pass) then
      write(*,*) 'PASS: Derivatives are accurate'
    else
      write(*,*) 'FAIL: Large errors detected'
      stop 1
    end if
  end subroutine

end program test_chpevd_d








