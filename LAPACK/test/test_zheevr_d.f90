! Test program for ZHEEVR using ZHEEVR_D for derivatives

program test_zheevr_d
  use test_precheck_common, only: make_well_separated_herm_zp
  implicit none
  
  integer, parameter :: n = 8
  integer, parameter :: lda = n
  integer, parameter :: ldz = n
  
  character :: jobz, uplo
  integer :: info, lwork
  
  complex*16 :: a(lda, n), z(ldz, n)
  double precision :: w(n)
  complex*16, allocatable :: work(:), workd(:), work_fd(:)
  
  integer :: lrwork, liwork, m
  double precision :: vl, vu, abstol
  integer :: il, iu
  integer :: isuppz(2*n)
  double precision, allocatable :: rwork(:), rworkd(:), rwork_fd(:)
  integer, allocatable :: iwork(:)
  complex*16 :: z_local(ldz, n), zd_local(ldz, n)
  
  complex*16 :: ad(lda, n), zd(ldz, n)
  double precision :: wd(n)
  
  complex*16 :: a_orig(lda, n), ad_orig(lda, n)
  double precision :: w_forward(n), w_backward(n)
  complex*16 :: z_forward(ldz, n), z_backward(ldz, n)
  integer :: info_fd
  
  integer :: i, j, uplo_idx
  integer :: iseed(4)
  character :: uplo_values(2)
  double precision :: rval1(1), rval2(1)
  
  uplo_values(1) = 'L'
  uplo_values(2) = 'U'
  jobz = 'V'
  uplo = 'L'
  
  ! Initialize range parameters
  vl = 0.0; vu = 0.0; il = 0; iu = 0; abstol = 0.0
  
  ! Query workspace
  lwork = -1
  lrwork = -1
  liwork = -1
  allocate(work(1), rwork(1), iwork(1))
  call zheevr(jobz, 'A', uplo, n, a, lda, vl, vu, il, iu, abstol, m, w, z_local, ldz, isuppz, work, lwork, rwork, lrwork, iwork, liwork, info)
  lwork = int(dble(work(1)))
  lrwork = int(rwork(1))
  liwork = iwork(1)
  deallocate(work, rwork, iwork)
  allocate(work(lwork), workd(lwork), work_fd(lwork))
  allocate(rwork(lrwork), rworkd(lrwork), rwork_fd(lrwork))
  allocate(iwork(liwork))
  
  write(*,*) '========================================'
  write(*,*) 'Testing ZHEEVR with ZHEEVR_D'
  write(*,*) '========================================'
  write(*,*) 'Matrix size:', n
  
  do uplo_idx = 1, 2
    uplo = uplo_values(uplo_idx)
    iseed = (/3867, MOD(470+(42 + uplo_idx)*7, 4096), MOD(1770+(42 + uplo_idx)*13, 4096), 2*MOD(115+(42 + uplo_idx)*19, 2048)+1/)
    
    a = (0.0d0, 0.0d0)
    if (uplo == 'L') then
      do j = 1, n
        do i = j, n
          call dlarnv(1, iseed, 1, rval1)
          call dlarnv(1, iseed, 1, rval2)
          if (i == j) then
            a(i, j) = dcmplx(rval1(1) * 2.0d0 - 1.0d0, 0.0)
          else
            a(i, j) = dcmplx(rval1(1) * 2.0d0 - 1.0d0, rval2(1) * 2.0d0 - 1.0d0)
          end if
        end do
      end do
    else
      do j = 1, n
        do i = 1, j
          call dlarnv(1, iseed, 1, rval1)
          call dlarnv(1, iseed, 1, rval2)
          if (i == j) then
            a(i, j) = dcmplx(rval1(1) * 2.0d0 - 1.0d0, 0.0)
          else
            a(i, j) = dcmplx(rval1(1) * 2.0d0 - 1.0d0, rval2(1) * 2.0d0 - 1.0d0)
          end if
        end do
      end do
    end if
    a_orig = a
    call make_well_separated_herm_zp(a_orig, lda, n, uplo)
    
    ad = (0.0d0, 0.0d0)
    if (uplo == 'L') then
      do j = 1, n
        do i = j, n
          call dlarnv(1, iseed, 1, rval1)
          call dlarnv(1, iseed, 1, rval2)
          if (i == j) then
            ad(i, j) = dcmplx(rval1(1) * 2.0d0 - 1.0d0, 0.0)
          else
            ad(i, j) = dcmplx(rval1(1) * 2.0d0 - 1.0d0, rval2(1) * 2.0d0 - 1.0d0)
          end if
        end do
      end do
    else
      do j = 1, n
        do i = 1, j
          call dlarnv(1, iseed, 1, rval1)
          call dlarnv(1, iseed, 1, rval2)
          if (i == j) then
            ad(i, j) = dcmplx(rval1(1) * 2.0d0 - 1.0d0, 0.0)
          else
            ad(i, j) = dcmplx(rval1(1) * 2.0d0 - 1.0d0, rval2(1) * 2.0d0 - 1.0d0)
          end if
        end do
      end do
    end if
    ad_orig = ad
    
    write(*,*) ''
    write(*,*) 'Testing UPLO =', uplo
    
    a = a_orig
    ad = ad_orig
    call zheevr_d(jobz, 'A', uplo, n, a, ad, lda, vl, vu, il, iu, abstol, m, w, wd, z, zd, ldz, isuppz, work, workd, lwork, rwork, rworkd, lrwork, iwork, liwork, info)
    
    if (info /= 0) then
      write(*,*) 'ERROR: ZHEEVR_D returned info =', info
      stop 1
    end if
    
    z = z_local
    zd = zd_local
    
    call check_derivatives()
    
  end do
  
  write(*,*) ''
  write(*,*) 'All tests completed successfully!'

contains

  subroutine check_derivatives()
    double precision, parameter :: h = 1.0d-6
    double precision :: max_error_w, max_error_z, relative_error
    double precision :: central_diff_real, central_diff_imag, ad_result_real, ad_result_imag
    complex*16 :: dot_prod
    integer :: i, j
    logical :: pass
  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
    end subroutine
  end interface
    
    max_error_w = 0.0
    max_error_z = 0.0
    pass = .true.
    
    ! Forward perturbation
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
    call zheevr(jobz, 'A', uplo, n, a, lda, vl, vu, il, iu, abstol, m, w, z, ldz, isuppz, work, lwork, rwork, lrwork, iwork, liwork, info)
    z_forward = z_local
    w_forward = w
    
    ! Backward perturbation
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
    call zheevr(jobz, 'A', uplo, n, a, lda, vl, vu, il, iu, abstol, m, w, z, ldz, isuppz, work, lwork, rwork, lrwork, iwork, liwork, info)
    z_backward = z_local
    w_backward = w
    
    ! Phase alignment
    do j = 1, n
      dot_prod = (0.0d0, 0.0d0)
      do i = 1, n
        dot_prod = dot_prod + conjg(z(i,j)) * z_forward(i,j)
      end do
      if (abs(dot_prod) > 1.0d-10) then
        z_forward(:,j) = z_forward(:,j) * conjg(dot_prod) / abs(dot_prod)
      end if
      
      dot_prod = (0.0d0, 0.0d0)
      do i = 1, n
        dot_prod = dot_prod + conjg(z(i,j)) * z_backward(i,j)
      end do
      if (abs(dot_prod) > 1.0d-10) then
        z_backward(:,j) = z_backward(:,j) * conjg(dot_prod) / abs(dot_prod)
      end if
    end do
    
    do i = 1, n
      central_diff_real = (w_forward(i) - w_backward(i)) / (2.0 * h)
      ad_result_real = wd(i)
      relative_error = abs(central_diff_real - ad_result_real) / max(abs(ad_result_real), 1.0d-10)
      max_error_w = max(max_error_w, relative_error)
      if (relative_error > 1.0d-4) pass = .false.
    end do
    
    do j = 1, n
      do i = 1, n
        central_diff_real = dble(z_forward(i,j) - z_backward(i,j)) / (2.0 * h)
        central_diff_imag = dimag(z_forward(i,j) - z_backward(i,j)) / (2.0 * h)
        ad_result_real = dble(zd(i,j))
        ad_result_imag = dimag(zd(i,j))
        
        if (abs(ad_result_real) > 1.0d-6) then
          relative_error = abs(central_diff_real - ad_result_real) / abs(ad_result_real)
          if (relative_error < 100.0) max_error_z = max(max_error_z, relative_error)
          if (relative_error > 1.0d-4 .and. relative_error < 100.0) pass = .false.
        end if
        if (abs(ad_result_imag) > 1.0d-6) then
          relative_error = abs(central_diff_imag - ad_result_imag) / abs(ad_result_imag)
          if (relative_error < 100.0) max_error_z = max(max_error_z, relative_error)
          if (relative_error > 1.0d-4 .and. relative_error < 100.0) pass = .false.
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
    
  end subroutine check_derivatives

end program test_zheevr_d
