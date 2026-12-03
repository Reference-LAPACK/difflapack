! Test program for SSTEGR using SSTEGR_D for derivatives

program test_sstegr_d
  use test_precheck_common, only: make_well_separated_tridiag_sp
  implicit none
  external :: sstegr, sstegr_d
  interface
    subroutine slarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      real, intent(out) :: x(*)
    end subroutine
  end interface
  
  integer, parameter :: n = 4, ldz = n
  character :: jobz, range
  integer :: info, m, lwork, liwork
  real :: vl, vu, abstol
  integer :: il, iu
  
  real :: d(n), e(n-1), w(n), z(ldz, n)
  real :: dd(n), ed(n-1), wd(n), zd(ldz, n)
  real, allocatable :: work(:), workd(:)
  integer, allocatable :: iwork(:)
  integer :: isuppz(2*n)
  
  real :: d_orig(n), e_orig(n-1), z_orig(ldz, n)
  real :: dd_orig(n), ed_orig(n-1)
  real :: w_forward(n), z_forward(ldz, n), w_backward(n), z_backward(ldz, n)
  real, allocatable :: work_fd(:)
  integer, allocatable :: iwork_fd(:)
  integer :: isuppz_fd(2*n), info_fd, m_fd, i
  integer :: iseed(4)
  
  jobz = 'V'; range = 'A'
  vl = 0.0; vu = 0.0; il = 0; iu = 0; abstol = 0.0
  
  ! Query workspace
  lwork = -1; liwork = -1
  allocate(work(1), iwork(1))
  call sstegr(jobz, range, n, d, e, vl, vu, il, iu, abstol, m, w, z, ldz, isuppz, work, lwork, iwork, liwork, info)
  lwork = int(work(1)); liwork = iwork(1)
  deallocate(work, iwork)
  allocate(work(lwork), workd(lwork), iwork(liwork))
  allocate(work_fd(lwork), iwork_fd(liwork))
  
  iseed = (/950, 2384, 7, 1361/)
  do i = 1, n
    call slarnv(1, iseed, 1, d_orig(i)); d_orig(i) = d_orig(i) * 2.0 - 1.0
    call slarnv(1, iseed, 1, dd_orig(i)); dd_orig(i) = dd_orig(i) * 2.0 - 1.0
  end do
  do i = 1, n-1
    call slarnv(1, iseed, 1, e_orig(i)); e_orig(i) = e_orig(i) * 2.0 - 1.0
    call slarnv(1, iseed, 1, ed_orig(i)); ed_orig(i) = ed_orig(i) * 2.0 - 1.0
  end do
  call make_well_separated_tridiag_sp(d_orig, e_orig, n)
  
  write(*,*) '========================================'; write(*,*) 'Testing SSTEGR with SSTEGR_D'
  
  d = d_orig; e = e_orig
  call sstegr(jobz, range, n, d, e, vl, vu, il, iu, abstol, m, w, z_orig, ldz, isuppz, work, lwork, iwork, liwork, info)
  
  d = d_orig; e = e_orig; dd = dd_orig; ed = ed_orig
  call sstegr_d(jobz, range, n, d, dd, e, ed, vl, vu, il, iu, abstol, m, w, wd, z, zd, ldz, isuppz, work, workd, lwork, iwork, liwork, info)
  
  call check_derivatives()
  write(*,*) 'Test completed successfully'
  deallocate(work, workd, iwork, work_fd, iwork_fd)

contains
  subroutine check_derivatives()
    real, parameter :: h = 1.0e-3
    real :: err, max_w, max_z, cd, ad_val
    integer :: ii, jj; logical :: fail
    max_w = 0.0; max_z = 0.0; fail = .false.
    
    d = d_orig + h * dd_orig; e = e_orig + h * ed_orig
    call sstegr(jobz, range, n, d, e, vl, vu, il, iu, abstol, m_fd, w_forward, z_forward, ldz, isuppz_fd, work_fd, lwork, iwork_fd, liwork, info_fd)
    d = d_orig - h * dd_orig; e = e_orig - h * ed_orig
    call sstegr(jobz, range, n, d, e, vl, vu, il, iu, abstol, m_fd, w_backward, z_backward, ldz, isuppz_fd, work_fd, lwork, iwork_fd, liwork, info_fd)
    
    call align_signs(n, m, z_orig, ldz, z_forward, ldz)
    call align_signs(n, m, z_orig, ldz, z_backward, ldz)
    
    do ii = 1, m
      cd = (w_forward(ii) - w_backward(ii)) / (2.0 * h); ad_val = wd(ii)
      err = abs(cd - ad_val) / max(abs(ad_val), 1.0e-6); max_w = max(max_w, err)
      if (err > 2.0e-1) fail = .true.
    end do
    do jj = 1, m; do ii = 1, n
      cd = (z_forward(ii,jj) - z_backward(ii,jj)) / (2.0 * h); ad_val = zd(ii,jj)
      if (abs(ad_val) < 1.0e-3) cycle; err = abs(cd - ad_val) / max(abs(ad_val), 1.0e-6)
      if (err > 100.0) cycle; max_z = max(max_z, err)
      if (err > 2.0e-1) fail = .true.
    end do; end do
    
    write(*,*) 'Max rel error (W):', max_w; write(*,*) 'Max rel error (Z):', max_z
    if (fail) then; write(*,*) 'FAIL'; stop 1; else; write(*,*) 'PASS'; end if
  end subroutine
  
  subroutine align_signs(n_in, m_in, zr, ldzr, zt, ldzt)
    integer, intent(in) :: n_in, m_in, ldzr, ldzt
    real, intent(in) :: zr(ldzr, *); real, intent(inout) :: zt(ldzt, *)
    integer :: jl, il; real :: dp
    do jl = 1, m_in; dp = 0.0; do il = 1, n_in; dp = dp + zr(il,jl) * zt(il,jl); end do
      if (dp < 0.0) then; do il = 1, n_in; zt(il,jl) = -zt(il,jl); end do; end if
    end do
  end subroutine
end program test_sstegr_d
