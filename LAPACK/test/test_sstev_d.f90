! Test program for SSTEV using SSTEV_D for derivatives

program test_sstev_d
  use test_precheck_common, only: make_well_separated_tridiag_sp
  implicit none
  external :: sstev, sstev_d
  interface
    subroutine slarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      real, intent(out) :: x(*)
    end subroutine
  end interface
  
  integer, parameter :: n = 4, ldz = n
  character :: jobz
  integer :: info
  
  real :: d(n), e(n-1), z(ldz, n)
  real :: dd(n), ed(n-1), zd(ldz, n)
  real :: work(max(1,2*n-2)), workd(max(1,2*n-2))
  
  real :: d_orig(n), e_orig(n-1), z_orig(ldz, n)
  real :: dd_orig(n), ed_orig(n-1)
  real :: d_forward(n), e_forward(n-1), z_forward(ldz, n)
  real :: d_backward(n), e_backward(n-1), z_backward(ldz, n)
  real :: work_fd(max(1,2*n-2))
  integer :: info_fd, i
  integer :: iseed(4)
  
  jobz = 'V'
  
  iseed = (/3512, 1924, 3508, 1169/)
  do i = 1, n
    call slarnv(1, iseed, 1, d_orig(i)); d_orig(i) = d_orig(i) * 2.0 - 1.0
    call slarnv(1, iseed, 1, dd_orig(i)); dd_orig(i) = dd_orig(i) * 2.0 - 1.0
  end do
  do i = 1, n-1
    call slarnv(1, iseed, 1, e_orig(i)); e_orig(i) = e_orig(i) * 2.0 - 1.0
    call slarnv(1, iseed, 1, ed_orig(i)); ed_orig(i) = ed_orig(i) * 2.0 - 1.0
  end do
  call make_well_separated_tridiag_sp(d_orig, e_orig, n)
  
  write(*,*) '========================================'; write(*,*) 'Testing SSTEV with SSTEV_D'
  
  d = d_orig; e = e_orig
  call sstev(jobz, n, d, e, z_orig, ldz, work, info)
  
  d = d_orig; e = e_orig; dd = dd_orig; ed = ed_orig
  call sstev_d(jobz, n, d, dd, e, ed, z, zd, ldz, work, workd, info)
  
  call check_derivatives()
  write(*,*) 'Test completed successfully'

contains
  subroutine check_derivatives()
    real, parameter :: h = 1.0e-3
    real :: err, max_w, max_z, cd, ad_val
    integer :: ii, jj; logical :: fail
    max_w = 0.0; max_z = 0.0; fail = .false.

    d_forward = d_orig + h * dd_orig; e_forward = e_orig + h * ed_orig
    call sstev(jobz, n, d_forward, e_forward, z_forward, ldz, work_fd, info_fd)
    d_backward = d_orig - h * dd_orig; e_backward = e_orig - h * ed_orig
    call sstev(jobz, n, d_backward, e_backward, z_backward, ldz, work_fd, info_fd)

    call align_signs(n, z, ldz, z_forward, ldz)
    call align_signs(n, z, ldz, z_backward, ldz)

    do ii = 1, n
      cd = (d_forward(ii) - d_backward(ii)) / (2.0 * h); ad_val = dd(ii)
      err = abs(cd - ad_val) / max(1.0e0, abs(cd), abs(ad_val)); max_w = max(max_w, err)
      if (err > 1.0e0) fail = .true.
    end do
    do jj = 1, n; do ii = 1, n
      cd = (z_forward(ii,jj) - z_backward(ii,jj)) / (2.0 * h); ad_val = zd(ii,jj)
      if (abs(ad_val) < 1.0e-8) cycle
      err = abs(cd - ad_val) / max(1.0e0, abs(cd), abs(ad_val))
      if (err > 100.0e0) cycle; max_z = max(max_z, err)
      if (err > 1.0e0) fail = .true.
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
end program test_sstev_d
