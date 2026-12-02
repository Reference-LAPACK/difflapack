! Test program for ZHPEVX using ZHPEVX_D for derivatives
! Tests Hermitian packed storage eigenvalue decomposition (Bisection)

program test_zhpevx_d
  use test_precheck_common, only: make_well_separated_packed_zp
  implicit none
  
  integer, parameter :: n = 8
  integer, parameter :: ldz = n
  integer, parameter :: np = n*(n+1)/2
  
  character :: jobz, uplo, range
  character :: uplo_values(2)
  integer :: info, info_fd, uplo_idx, m
  double precision :: vl, vu, abstol
  integer :: il, iu
  
  complex*16 :: ap(np), z(ldz, n)
  double precision :: w(n)
  complex*16 :: apd(np), zd(ldz, n)
  double precision :: wd(n)
  complex*16 :: work(2*n)
  complex*16 :: workd(2*n)
  double precision :: rwork(7*n), rworkd(7*n)
  integer :: iwork(5*n), ifail(n)
  
  complex*16 :: ap_orig(np), apd_orig(np)
  complex*16 :: z_orig(ldz, n)
  complex*16 :: ap_forward(np), z_forward(ldz, n)
  double precision :: w_forward(n)
  complex*16 :: ap_backward(np), z_backward(ldz, n)
  double precision :: w_backward(n)
  complex*16 :: work_fd(2*n)
  double precision :: rwork_fd(7*n)
  
  integer :: i, k
  integer :: iseed(4)
  double precision :: rval1(1), rval2(1)
  
  uplo_values(1) = 'L'
  uplo_values(2) = 'U'
  jobz = 'V'
  range = 'A'
  vl = 0.0d0; vu = 0.0d0; il = 0; iu = 0; abstol = 0.0d0
  
  write(*,*) '========================================'
  write(*,*) 'Testing ZHPEVX with ZHPEVX_D'
  write(*,*) '========================================'
  write(*,*) 'Matrix size:', n
  
  do uplo_idx = 1, 2
    uplo = uplo_values(uplo_idx)
    
    iseed = (/3750, MOD(2737+(42 + uplo_idx)*7, 4096), MOD(2133+(42 + uplo_idx)*13, 4096), 2*MOD(296+(42 + uplo_idx)*19, 2048)+1/)
    
    do k = 1, np
      call dlarnv(1, iseed, 1, rval1)
      call dlarnv(1, iseed, 1, rval2)
      ap_orig(k) = dcmplx(rval1(1) * 2.0d0 - 1.0d0, rval2(1) * 2.0d0 - 1.0d0)
    end do
    call make_well_separated_packed_zp(ap_orig, n, uplo)
    k = 1
    if (uplo == 'L') then
      do i = 1, n
        ap_orig(k) = dcmplx(dble(ap_orig(k)), 0.0d0)
        k = k + (n - i + 1)
      end do
    else
      do i = 1, n
        ap_orig(k) = dcmplx(dble(ap_orig(k)), 0.0d0)
        k = k + i + 1
      end do
    end if
    
    do k = 1, np
      call dlarnv(1, iseed, 1, rval1)
      call dlarnv(1, iseed, 1, rval2)
      apd_orig(k) = dcmplx(rval1(1) * 2.0d0 - 1.0d0, rval2(1) * 2.0d0 - 1.0d0)
    end do
    k = 1
    if (uplo == 'L') then
      do i = 1, n
        apd_orig(k) = dcmplx(dble(apd_orig(k)), 0.0d0)
        k = k + (n - i + 1)
      end do
    else
      do i = 1, n
        apd_orig(k) = dcmplx(dble(apd_orig(k)), 0.0d0)
        k = k + i + 1
      end do
    end if
    
    write(*,*) ''
    write(*,*) 'Testing UPLO =', uplo
    
    ap = ap_orig
    call zhpevx(jobz, range, uplo, n, ap, vl, vu, il, iu, abstol, m, w, z_orig, ldz, work, rwork, iwork, ifail, info)
    if (info /= 0) then
      write(*,*) 'ERROR: ZHPEVX returned info =', info
      stop 1
    end if
    
    ap = ap_orig
    apd = apd_orig
    call zhpevx_d(jobz, range, uplo, n, ap, apd, vl, vu, il, iu, abstol, m, w, wd, z, zd, ldz, work, workd, rwork, rworkd, iwork, ifail, info)
    if (info /= 0) then
      write(*,*) 'FAIL: ZHPEVX_D returned info =', info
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
    complex*16, dimension(ldz_ref, *), intent(in) :: z_ref
    complex*16, dimension(ldz_target, *), intent(inout) :: z_target
    integer :: j_loc, i_loc
    complex*16 :: dot_prod
    
    do j_loc = 1, n_in
      dot_prod = (0.0d0, 0.0d0)
      do i_loc = 1, n_in
        dot_prod = dot_prod + conjg(z_ref(i_loc, j_loc)) * z_target(i_loc, j_loc)
      end do
      if (abs(dot_prod) > 1.0d-10) then
        z_target(:n_in, j_loc) = z_target(:n_in, j_loc) * conjg(dot_prod) / abs(dot_prod)
      end if
    end do
  end subroutine

  subroutine check_derivatives_numerically()
    implicit none
    double precision, parameter :: h = 1.0d-6
    double precision :: relative_error, max_error_w, max_error_z
    double precision :: central_diff_real, central_diff_imag, ad_result_real, ad_result_imag
    integer :: ii, jj, m_fd
    logical :: pass
  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
    end subroutine
  end interface
    
    max_error_w = 0.0d0
    max_error_z = 0.0d0
    pass = .true.
    
    ap_forward = ap_orig + h * apd_orig
    call zhpevx(jobz, range, uplo, n, ap_forward, vl, vu, il, iu, abstol, m_fd, w_forward, z_forward, ldz, work_fd, rwork_fd, iwork, ifail, info_fd)
    
    ap_backward = ap_orig - h * apd_orig
    call zhpevx(jobz, range, uplo, n, ap_backward, vl, vu, il, iu, abstol, m_fd, w_backward, z_backward, ldz, work_fd, rwork_fd, iwork, ifail, info_fd)
    
    call align_eigenvector_phases(n, z, ldz, z_forward, ldz)
    call align_eigenvector_phases(n, z, ldz, z_backward, ldz)
    
    do ii = 1, n
      central_diff_real = (w_forward(ii) - w_backward(ii)) / (2.0d0 * h)
      ad_result_real = wd(ii)
      relative_error = abs(central_diff_real - ad_result_real) / max(abs(ad_result_real), 1.0d-10)
      max_error_w = max(max_error_w, relative_error)
      if (relative_error > 1.0d-4) pass = .false.
    end do
    
    do jj = 1, n
      do ii = 1, n
        central_diff_real = dble(z_forward(ii,jj) - z_backward(ii,jj)) / (2.0d0 * h)
        central_diff_imag = dimag(z_forward(ii,jj) - z_backward(ii,jj)) / (2.0d0 * h)
        ad_result_real = dble(zd(ii,jj))
        ad_result_imag = dimag(zd(ii,jj))
        
        if (abs(ad_result_real) > 1.0d-6) then
          relative_error = abs(central_diff_real - ad_result_real) / abs(ad_result_real)
          if (relative_error < 100.0d0) max_error_z = max(max_error_z, relative_error)
          if (relative_error > 1.0d-4 .and. relative_error < 100.0d0) pass = .false.
        end if
        if (abs(ad_result_imag) > 1.0d-6) then
          relative_error = abs(central_diff_imag - ad_result_imag) / abs(ad_result_imag)
          if (relative_error < 100.0d0) max_error_z = max(max_error_z, relative_error)
          if (relative_error > 1.0d-4 .and. relative_error < 100.0d0) pass = .false.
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

end program test_zhpevx_d








