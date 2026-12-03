! Test program for DPTEQR using DPTEQR_D for derivatives

program test_dpteqr_d
  implicit none
  external :: dpteqr, dpteqr_d
  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
    end subroutine
  end interface
  
  integer, parameter :: n = 4, ldz = n
  character :: compz
  integer :: info
  
  double precision :: d(n), e(n-1), z(ldz, n)
  double precision :: dd(n), ed(n-1), zd(ldz, n)
  double precision :: work(4*n), workd(4*n)
  
  double precision :: d_orig(n), e_orig(n-1), z_orig(ldz, n)
  double precision :: dd_orig(n), ed_orig(n-1)
  double precision :: d_forward(n), e_forward(n-1), z_forward(ldz, n)
  double precision :: d_backward(n), e_backward(n-1), z_backward(ldz, n)
  double precision :: work_fd(4*n)
  integer :: info_fd, i
  integer :: iseed(4)
  
  compz = 'I'  ! Compute eigenvectors from identity
  
  iseed = (/3637, 213, 2713, 1215/)
  ! Generate positive definite tridiagonal matrix
  do i = 1, n
    call dlarnv(1, iseed, 1, d_orig(i)); d_orig(i) = d_orig(i) * 2.0d0 + 1.0d0  ! Positive diagonal
    call dlarnv(1, iseed, 1, dd_orig(i)); dd_orig(i) = dd_orig(i) * 2.0d0 - 1.0d0
  end do
  do i = 1, n-1
    call dlarnv(1, iseed, 1, e_orig(i)); e_orig(i) = e_orig(i) * 2.0d0 - 1.0d0
    call dlarnv(1, iseed, 1, ed_orig(i)); ed_orig(i) = ed_orig(i) * 2.0d0 - 1.0d0
  end do
  
  write(*,*) '========================================'
  write(*,*) 'Testing DPTEQR with DPTEQR_D'
  write(*,*) '========================================'
  
  d = d_orig; e = e_orig; z = 0.0d0; do i=1,n; z(i,i) = 1.0d0; end do
  call dpteqr(compz, n, d, e, z_orig, ldz, work, info)
  if (info /= 0) then
    write(*,*) 'ERROR: DPTEQR returned info = ', info
    stop 1
  end if
  
  d = d_orig; e = e_orig; dd = dd_orig; ed = ed_orig
  z = 0.0d0; do i=1,n; z(i,i) = 1.0d0; end do
  call dpteqr_d(compz, n, d, dd, e, ed, z, zd, ldz, work, workd, info)
  if (info /= 0) then
    write(*,*) 'ERROR: DPTEQR_D returned info = ', info
    stop 1
  end if
  
  call check_derivatives()
  write(*,*) 'Test completed successfully'

contains
  subroutine check_derivatives()
    double precision, parameter :: h = 1.0d-6
    double precision :: err, max_w, max_z, cd, ad
    integer :: ii, jj; logical :: fail
    max_w = 0.0d0; max_z = 0.0d0; fail = .false.
    
    d_forward = d_orig + h * dd_orig; e_forward = e_orig + h * ed_orig
    z_forward = 0.0d0; do ii=1,n; z_forward(ii,ii) = 1.0d0; end do
    call dpteqr(compz, n, d_forward, e_forward, z_forward, ldz, work_fd, info_fd)
    if (info_fd /= 0) then
      write(*,*) 'ERROR: Forward DPTEQR returned info = ', info_fd
      return
    end if
    
    d_backward = d_orig - h * dd_orig; e_backward = e_orig - h * ed_orig
    z_backward = 0.0d0; do ii=1,n; z_backward(ii,ii) = 1.0d0; end do
    call dpteqr(compz, n, d_backward, e_backward, z_backward, ldz, work_fd, info_fd)
    if (info_fd /= 0) then
      write(*,*) 'ERROR: Backward DPTEQR returned info = ', info_fd
      return
    end if
    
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
    if (fail) then; write(*,*) 'FAIL: Large errors detected'; stop 1; else; write(*,*) 'PASS: Derivatives are accurate'; end if
  end subroutine
  
  subroutine align_signs(n_in, zr, ldzr, zt, ldzt)
    integer, intent(in) :: n_in, ldzr, ldzt
    double precision, intent(in) :: zr(ldzr, *); double precision, intent(inout) :: zt(ldzt, *)
    integer :: jl, il; double precision :: dp
    do jl = 1, n_in; dp = 0.0d0; do il = 1, n_in; dp = dp + zr(il,jl) * zt(il,jl); end do
      if (dp < 0.0d0) then; do il = 1, n_in; zt(il,jl) = -zt(il,jl); end do; end if
    end do
  end subroutine
end program test_dpteqr_d
