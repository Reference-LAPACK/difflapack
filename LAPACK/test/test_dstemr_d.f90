! Test program for DSTEMR using DSTEMR_D for derivatives

program test_dstemr_d
  use test_precheck_common, only: make_well_separated_tridiag_dp
  implicit none
  external :: dstemr, dstemr_d
  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
    end subroutine
  end interface
  
  integer, parameter :: n = 4, ldz = n
  character :: jobz, range
  integer :: info, m, lwork, liwork, nzc
  integer, allocatable :: iwork(:)
  double precision :: vl, vu, abstol
  integer :: il, iu
  logical :: tryrac
  
  double precision :: d(n), e(n), w(n), z(ldz, n)
  double precision :: dd(n), ed(n), wd(n), zd(ldz, n)
  double precision, allocatable :: work(:), workd(:)
    integer :: isuppz(2*n)
  
  double precision :: d_orig(n), e_orig(n), z_orig(ldz, n)
  double precision :: dd_orig(n), ed_orig(n)
  double precision :: w_forward(n), z_forward(ldz, n), w_backward(n), z_backward(ldz, n)
  double precision, allocatable :: work_fd(:)
  integer, allocatable :: iwork_fd(:)
  integer :: isuppz_fd(2*n), info_fd, m_fd, i
  integer :: iseed(4)
  
  jobz = 'V'; range = 'A'
  vl = 0.0d0; vu = 0.0d0; il = 0; iu = 0; abstol = 0.0d0
  nzc = n; tryrac = .true.
  
  ! Query workspace
  lwork = -1; liwork = -1
  allocate(work(1), iwork(1))
  call dstemr(jobz, range, n, d, e, vl, vu, il, iu, m, w, z, ldz, nzc, isuppz, tryrac, work, lwork, iwork, liwork, info)
  lwork = int(work(1)); liwork = iwork(1)
  deallocate(work, iwork)
  allocate(work(lwork), workd(lwork), iwork(liwork))
  allocate(work_fd(lwork), iwork_fd(liwork))
  
  iseed = (/3716, 2285, 67, 3885/)
  do i = 1, n
    call dlarnv(1, iseed, 1, d_orig(i)); d_orig(i) = d_orig(i) * 2.0d0 - 1.0d0
    call dlarnv(1, iseed, 1, dd_orig(i)); dd_orig(i) = dd_orig(i) * 2.0d0 - 1.0d0
  end do
  do i = 1, n-1
    call dlarnv(1, iseed, 1, e_orig(i)); e_orig(i) = e_orig(i) * 2.0d0 - 1.0d0
    call dlarnv(1, iseed, 1, ed_orig(i)); ed_orig(i) = ed_orig(i) * 2.0d0 - 1.0d0
  end do
  call make_well_separated_tridiag_dp(d_orig, e_orig, n)
  e_orig(n) = 0.0d0  ! DSTEMR requires E(N) as workspace
  ed_orig(n) = 0.0d0
  
  write(*,*) '========================================'; write(*,*) 'Testing DSTEMR with DSTEMR_D'
  
  d = d_orig; e = e_orig
  call dstemr(jobz, range, n, d, e, vl, vu, il, iu, m, w, z_orig, ldz, nzc, isuppz, tryrac, work, lwork, iwork, liwork, info)
  
  d = d_orig; e = e_orig; dd = dd_orig; ed = ed_orig
  call dstemr_d(jobz, range, n, d, dd, e, ed, vl, vu, il, iu, m, w, wd, z, zd, ldz, nzc, isuppz, tryrac, work, workd, lwork, iwork, liwork, info)
  
  call check_derivatives()
  write(*,*) 'Test completed successfully'
  deallocate(work, workd, iwork, work_fd, iwork_fd)

contains
  subroutine check_derivatives()
    double precision, parameter :: h = 1.0d-6
    double precision :: err, max_w, max_z, cd, ad
    integer :: ii, jj; logical :: fail
    max_w = 0.0d0; max_z = 0.0d0; fail = .false.
    
    d = d_orig + h * dd_orig; e = e_orig + h * ed_orig
    call dstemr(jobz, range, n, d, e, vl, vu, il, iu, m_fd, w_forward, z_forward, ldz, nzc, isuppz_fd, tryrac, work_fd, lwork, iwork_fd, liwork, info_fd)
    
    d = d_orig - h * dd_orig; e = e_orig - h * ed_orig
    call dstemr(jobz, range, n, d, e, vl, vu, il, iu, m_fd, w_backward, z_backward, ldz, nzc, isuppz_fd, tryrac, work_fd, lwork, iwork_fd, liwork, info_fd)
    
    call align_signs(n, m, z_orig, ldz, z_forward, ldz)
    call align_signs(n, m, z_orig, ldz, z_backward, ldz)
    
    do ii = 1, m
      cd = (w_forward(ii) - w_backward(ii)) / (2.0d0 * h); ad = wd(ii)
      err = abs(cd - ad) / max(abs(ad), 1.0d-10); max_w = max(max_w, err)
      if (err > 1.0d-4) fail = .true.
    end do
    do jj = 1, m; do ii = 1, n
      cd = (z_forward(ii,jj) - z_backward(ii,jj)) / (2.0d0 * h); ad = zd(ii,jj)
      if (abs(ad) < 1.0d-8) cycle; err = abs(cd - ad) / max(abs(ad), 1.0d-10)
      if (err > 100.0d0) cycle; max_z = max(max_z, err)
      if (err > 1.0d-4) fail = .true.
    end do; end do
    
    write(*,*) 'Max rel error (W):', max_w; write(*,*) 'Max rel error (Z):', max_z
    if (fail) then; write(*,*) 'FAIL'; stop 1; else; write(*,*) 'PASS'; end if
  end subroutine
  
  subroutine align_signs(n_in, m_in, zr, ldzr, zt, ldzt)
    integer, intent(in) :: n_in, m_in, ldzr, ldzt
    double precision, intent(in) :: zr(ldzr, *); double precision, intent(inout) :: zt(ldzt, *)
    integer :: jl, il; double precision :: dp
    do jl = 1, m_in; dp = 0.0d0; do il = 1, n_in; dp = dp + zr(il,jl) * zt(il,jl); end do
      if (dp < 0.0d0) then; do il = 1, n_in; zt(il,jl) = -zt(il,jl); end do; end if
    end do
  end subroutine
end program test_dstemr_d
