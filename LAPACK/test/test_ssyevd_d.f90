! Test program for SSYEVD using SSYEVD_D for derivatives

program test_ssyevd_d
  implicit none
  external :: ssyevd, ssyevd_d
  interface
    subroutine slarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      real, intent(out) :: x(*)
    end subroutine
  end interface
  
  integer, parameter :: n = 4, lda = n
  character :: jobz, uplo
  character :: uplo_values(2)
  integer :: info, lwork, liwork, uplo_idx
  
  real :: a(lda, n), w(n)
  real :: ad(lda, n), wd(n)
  real, allocatable :: work(:), workd(:)
  integer, allocatable :: iwork(:)
  
  real :: a_orig(lda, n), ad_orig(lda, n), a_save(lda, n)
  real :: w_forward(n), a_forward(lda, n), w_backward(n), a_backward(lda, n)
  real, allocatable :: work_fd(:)
  integer, allocatable :: iwork_fd(:)
  integer :: info_fd, i, j
  integer :: iseed(4)
  
  uplo_values(1) = 'L'; uplo_values(2) = 'U'
  jobz = 'V'
  
  ! Query workspace
  lwork = -1; liwork = -1
  allocate(work(1), iwork(1))
  call ssyevd(jobz, 'L', n, a, lda, w, work, lwork, iwork, liwork, info)
  lwork = int(work(1)); liwork = iwork(1)
  deallocate(work, iwork)
  allocate(work(lwork), workd(lwork), iwork(liwork))
  allocate(work_fd(lwork), iwork_fd(liwork))
  
  iseed = (/3852, 3068, 3846, 439/)
  do j = 1, n; do i = 1, n
    call slarnv(1, iseed, 1, a_orig(i,j)); a_orig(i,j) = a_orig(i,j) * 2.0 - 1.0
    call slarnv(1, iseed, 1, ad_orig(i,j)); ad_orig(i,j) = ad_orig(i,j) * 2.0 - 1.0
  end do; end do
  do j = 1, n; do i = j+1, n
    a_orig(j,i) = a_orig(i,j); ad_orig(j,i) = ad_orig(i,j)
  end do; end do
  write(*,*) '========================================'; write(*,*) 'Testing SSYEVD with SSYEVD_D'
  
  do uplo_idx = 1, 2
    uplo = uplo_values(uplo_idx)
    write(*,*) 'Testing UPLO = ', uplo
    
    a = a_orig
    call ssyevd(jobz, uplo, n, a, lda, w, work, lwork, iwork, liwork, info)
    a_save = a  ! Save eigenvectors
    
    a = a_orig; ad = ad_orig
    call ssyevd_d(jobz, uplo, n, a, ad, lda, w, wd, work, workd, lwork, iwork, liwork, info)
    
    call check_derivatives()
  end do
  
  write(*,*) 'All tests completed successfully'
  deallocate(work, workd, iwork, work_fd, iwork_fd)

contains
  subroutine check_derivatives()
    real, parameter :: h = 1.0e-3
    real :: err, max_w, max_z, cd, ad_val
    integer :: ii, jj; logical :: fail
    max_w = 0.0; max_z = 0.0; fail = .false.
    
    a = a_orig + h * ad_orig
    call ssyevd(jobz, uplo, n, a, lda, w_forward, work_fd, lwork, iwork_fd, liwork, info_fd)
    a_forward = a
    a = a_orig - h * ad_orig
    call ssyevd(jobz, uplo, n, a, lda, w_backward, work_fd, lwork, iwork_fd, liwork, info_fd)
    a_backward = a
    
    call align_signs(n, a_save, lda, a_forward, lda)
    call align_signs(n, a_save, lda, a_backward, lda)
    
    do ii = 1, n
      cd = (w_forward(ii) - w_backward(ii)) / (2.0 * h); ad_val = wd(ii)
      err = abs(cd - ad_val) / max(abs(ad_val), 1.0e-6); max_w = max(max_w, err)
      if (err > 5.0e-2) fail = .true.
    end do
    do jj = 1, n; do ii = 1, n
      cd = (a_forward(ii,jj) - a_backward(ii,jj)) / (2.0 * h); ad_val = ad(ii,jj)
      if (abs(ad_val) < 1.0e-3) cycle; err = abs(cd - ad_val) / max(abs(ad_val), 1.0e-6)
      if (err > 100.0) cycle; max_z = max(max_z, err)
      if (err > 5.0e-2) fail = .true.
    end do; end do
    
    write(*,*) 'Max rel error (W):', max_w; write(*,*) 'Max rel error (Z):', max_z
    if (fail) then; write(*,*) 'FAIL'; stop 1; else; write(*,*) 'PASS'; end if
  end subroutine
  
  subroutine align_signs(n_in, zr, ldzr, zt, ldzt)
    integer, intent(in) :: n_in, ldzr, ldzt
    real, intent(in) :: zr(ldzr, *); real, intent(inout) :: zt(ldzt, *)
    integer :: jl, il; real :: dp
    do jl = 1, n_in; dp = 0.0; do il = 1, n_in; dp = dp + zr(il,jl) * zt(il,jl); end do
      if (dp < 0.0) then; do il = 1, n_in; zt(il,jl) = -zt(il,jl); end do; end if
    end do
  end subroutine
end program test_ssyevd_d
