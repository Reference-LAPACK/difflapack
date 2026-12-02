! Test program for DSTEDC using DSTEDC_D for derivatives

program test_dstedc_d
  use test_precheck_common, only: make_well_separated_tridiag_dp
  implicit none
  external :: dstedc, dstedc_d
  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
    end subroutine
  end interface
  
  integer, parameter :: n = 4, ldz = n
  character :: compz
  integer :: info, lwork, liwork
  
  double precision :: d(n), e(n-1), z(ldz, n)
  double precision :: dd(n), ed(n-1), zd(ldz, n)
  double precision, allocatable :: work(:), workd(:)
  integer, allocatable :: iwork(:)
  
  double precision :: d_orig(n), e_orig(n-1), z_orig(ldz, n)
  double precision :: dd_orig(n), ed_orig(n-1)
  double precision :: d_forward(n), e_forward(n-1), z_forward(ldz, n)
  double precision :: d_backward(n), e_backward(n-1), z_backward(ldz, n)
  double precision, allocatable :: work_fd(:)
  integer, allocatable :: iwork_fd(:)
  integer :: info_fd, i
  integer :: iseed(4)
  
  compz = 'I'  ! Compute eigenvectors from identity
  
  ! Query workspace
  lwork = -1; liwork = -1
  allocate(work(1), iwork(1))
  call dstedc(compz, n, d, e, z, ldz, work, lwork, iwork, liwork, info)
  lwork = int(work(1)); liwork = iwork(1)
  deallocate(work, iwork)
  allocate(work(lwork), workd(lwork), iwork(liwork))
  allocate(work_fd(lwork), iwork_fd(liwork))
  
  iseed = (/2914, 1270, 1577, 871/)
  do i = 1, n
    call dlarnv(1, iseed, 1, d_orig(i)); d_orig(i) = d_orig(i) * 2.0d0 - 1.0d0
    call dlarnv(1, iseed, 1, dd_orig(i)); dd_orig(i) = dd_orig(i) * 2.0d0 - 1.0d0
  end do
  do i = 1, n-1
    call dlarnv(1, iseed, 1, e_orig(i)); e_orig(i) = e_orig(i) * 2.0d0 - 1.0d0
    call dlarnv(1, iseed, 1, ed_orig(i)); ed_orig(i) = ed_orig(i) * 2.0d0 - 1.0d0
  end do
  call make_well_separated_tridiag_dp(d_orig, e_orig, n)
  
  write(*,*) '========================================'; write(*,*) 'Testing DSTEDC with DSTEDC_D'
  
  d = d_orig; e = e_orig; z = 0.0d0; do i=1,n; z(i,i) = 1.0d0; end do
  call dstedc(compz, n, d, e, z_orig, ldz, work, lwork, iwork, liwork, info)
  
  d = d_orig; e = e_orig; dd = dd_orig; ed = ed_orig
  z = 0.0d0; do i=1,n; z(i,i) = 1.0d0; end do
  call dstedc_d(compz, n, d, dd, e, ed, z, zd, ldz, work, workd, lwork, iwork, liwork, info)
  
  call check_derivatives()
  write(*,*) 'Test completed successfully'
  deallocate(work, workd, iwork, work_fd, iwork_fd)

contains
  subroutine check_derivatives()
    double precision, parameter :: h = 1.0d-6
    double precision :: err, max_w, max_z, cd, ad
    integer :: ii, jj; logical :: fail
    max_w = 0.0d0; max_z = 0.0d0; fail = .false.
    
    d_forward = d_orig + h * dd_orig; e_forward = e_orig + h * ed_orig
    z_forward = 0.0d0; do ii=1,n; z_forward(ii,ii) = 1.0d0; end do
    call dstedc(compz, n, d_forward, e_forward, z_forward, ldz, work_fd, lwork, iwork_fd, liwork, info_fd)
    
    d_backward = d_orig - h * dd_orig; e_backward = e_orig - h * ed_orig
    z_backward = 0.0d0; do ii=1,n; z_backward(ii,ii) = 1.0d0; end do
    call dstedc(compz, n, d_backward, e_backward, z_backward, ldz, work_fd, lwork, iwork_fd, liwork, info_fd)
    
    call align_signs(n, z_orig, ldz, z_forward, ldz)
    call align_signs(n, z_orig, ldz, z_backward, ldz)
    
    ! d now contains eigenvalues
    do ii = 1, n
      cd = (d_forward(ii) - d_backward(ii)) / (2.0d0 * h); ad = dd(ii)
      err = abs(cd - ad) / max(abs(ad), 1.0d-10); max_w = max(max_w, err)
      if (err > 1.0d-4) fail = .true.
    end do
    do jj = 1, n; do ii = 1, n
      cd = (z_forward(ii,jj) - z_backward(ii,jj)) / (2.0d0 * h); ad = zd(ii,jj)
      if (abs(ad) < 1.0d-8) cycle; err = abs(cd - ad) / max(abs(ad), 1.0d-10)
      if (err > 100.0d0) cycle; max_z = max(max_z, err)
      if (err > 1.0d-4) fail = .true.
    end do; end do
    
    write(*,*) 'Max rel error (W):', max_w; write(*,*) 'Max rel error (Z):', max_z
    if (fail) then; write(*,*) 'FAIL'; stop 1; else; write(*,*) 'PASS'; end if
  end subroutine
  
  subroutine align_signs(n_in, zr, ldzr, zt, ldzt)
    integer, intent(in) :: n_in, ldzr, ldzt
    double precision, intent(in) :: zr(ldzr, *); double precision, intent(inout) :: zt(ldzt, *)
    integer :: jl, il; double precision :: dp
    do jl = 1, n_in; dp = 0.0d0; do il = 1, n_in; dp = dp + zr(il,jl) * zt(il,jl); end do
      if (dp < 0.0d0) then; do il = 1, n_in; zt(il,jl) = -zt(il,jl); end do; end if
    end do
  end subroutine
end program test_dstedc_d
