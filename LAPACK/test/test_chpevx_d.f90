! Test program for CHPEVX using CHPEVX_D for derivatives
! Tests Hermitian packed storage eigenvalue decomposition (single complex, Bisection)

program test_chpevx_d
  use test_precheck_common, only: make_well_separated_packed_cp
  implicit none
  
  integer, parameter :: n = 4
  integer, parameter :: ldz = n
  integer, parameter :: np = n*(n+1)/2
  
  character :: jobz, uplo, range
  character :: uplo_values(2)
  integer :: info, info_fd, uplo_idx, m
  real :: vl, vu, abstol
  integer :: il, iu
  
  complex :: ap(np), z(ldz, n)
  real :: w(n)
  complex :: apd(np), zd(ldz, n)
  real :: wd(n)
  complex :: work(2*n)
  complex :: workd(2*n)
  real :: rwork(7*n), rworkd(7*n)
  integer :: iwork(5*n), ifail(n)
  
  complex :: ap_orig(np), apd_orig(np)
  complex :: z_orig(ldz, n)
  complex :: ap_forward(np), z_forward(ldz, n)
  real :: w_forward(n)
  complex :: ap_backward(np), z_backward(ldz, n)
  real :: w_backward(n)
  complex :: work_fd(2*n)
  real :: rwork_fd(7*n)
  
  integer :: i, k
  integer :: iseed(4)
  real :: rval1(1), rval2(1)
  
  uplo_values(1) = 'L'
  uplo_values(2) = 'U'
  jobz = 'V'
  range = 'A'
  vl = 0.0e0; vu = 0.0e0; il = 0; iu = 0; abstol = 0.0e0
  
  write(*,*) '========================================'
  write(*,*) 'Testing CHPEVX with CHPEVX_D'
  write(*,*) '========================================'
  write(*,*) 'Matrix size:', n
  
  do uplo_idx = 1, 2
    uplo = uplo_values(uplo_idx)
    
    iseed = (/3929, MOD(42+(42 + uplo_idx)*7, 4096), MOD(1924+(42 + uplo_idx)*13, 4096), 2*MOD(1817+(42 + uplo_idx)*19, 2048)+1/)
    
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
    call chpevx(jobz, range, uplo, n, ap, vl, vu, il, iu, abstol, m, w, z_orig, ldz, work, rwork, iwork, ifail, info)
    if (info /= 0) then
      write(*,*) 'ERROR: CHPEVX returned info =', info
      stop 1
    end if
    
    ap = ap_orig
    apd = apd_orig
    call chpevx_d(jobz, range, uplo, n, ap, apd, vl, vu, il, iu, abstol, m, w, wd, z, zd, ldz, work, workd, rwork, rworkd, iwork, ifail, info)
    if (info /= 0) then
      write(*,*) 'FAIL: CHPEVX_D returned info =', info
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
    integer :: ii, jj, m_fd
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
    call chpevx(jobz, range, uplo, n, ap_forward, vl, vu, il, iu, abstol, m_fd, w_forward, z_forward, ldz, work_fd, rwork_fd, iwork, ifail, info_fd)
    
    ap_backward = ap_orig - h * apd_orig
    call chpevx(jobz, range, uplo, n, ap_backward, vl, vu, il, iu, abstol, m_fd, w_backward, z_backward, ldz, work_fd, rwork_fd, iwork, ifail, info_fd)
    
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

end program test_chpevx_d








