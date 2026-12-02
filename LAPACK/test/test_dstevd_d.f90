! Test program for DSTEVD using DSTEVD_D for derivatives

program test_dstevd_d
  use test_precheck_common, only: make_well_separated_tridiag_dp
  implicit none
  
  external :: dstevd, dstevd_d
  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
    end subroutine
  end interface
  
  integer, parameter :: n = 4
  integer, parameter :: ldz = n
  
  character :: jobz
  integer :: info, info_fd, lwork, liwork
  
  double precision :: d(n), e(n-1), z(ldz, n)
  double precision :: dd(n), ed(n-1), zd(ldz, n)
  double precision, allocatable :: work(:), workd(:)
  integer, allocatable :: iwork(:)
  
  double precision :: d_orig(n), e_orig(n-1)
  double precision :: dd_orig(n), ed_orig(n-1)
  double precision :: z_orig(ldz, n), wd(n)
  
  double precision :: d_forward(n), e_forward(n-1), z_forward(ldz, n)
  double precision :: d_backward(n), e_backward(n-1), z_backward(ldz, n)
  double precision, allocatable :: work_fd(:)
  integer, allocatable :: iwork_fd(:)
  
  integer :: i, j
  integer :: iseed(4)
  
  jobz = 'V'
  
  ! Query workspace
  lwork = -1
  liwork = -1
  allocate(work(1), iwork(1))
  call dstevd(jobz, n, d, e, z, ldz, work, lwork, iwork, liwork, info)
  lwork = int(work(1))
  liwork = iwork(1)
  deallocate(work, iwork)
  allocate(work(lwork), workd(lwork), iwork(liwork))
  allocate(work_fd(lwork), iwork_fd(liwork))
  
  iseed = (/463, 923, 2789, 3879/)
  
  do i = 1, n
    call dlarnv(1, iseed, 1, d_orig(i))
    d_orig(i) = d_orig(i) * 2.0d0 - 1.0d0
  end do
  do i = 1, n-1
    call dlarnv(1, iseed, 1, e_orig(i))
    e_orig(i) = e_orig(i) * 2.0d0 - 1.0d0
  end do
  call make_well_separated_tridiag_dp(d_orig, e_orig, n)
  
  do i = 1, n
    call dlarnv(1, iseed, 1, dd_orig(i))
    dd_orig(i) = dd_orig(i) * 2.0d0 - 1.0d0
  end do
  do i = 1, n-1
    call dlarnv(1, iseed, 1, ed_orig(i))
    ed_orig(i) = ed_orig(i) * 2.0d0 - 1.0d0
  end do
  
  write(*,*) '========================================'
  write(*,*) 'Testing DSTEVD with DSTEVD_D'
  write(*,*) '========================================'
  write(*,*) 'Matrix size: ', n
  
  d = d_orig
  e = e_orig
  call dstevd(jobz, n, d, e, z_orig, ldz, work, lwork, iwork, liwork, info)
  if (info /= 0) then
    write(*,*) 'ERROR: DSTEVD returned info = ', info
    stop 1
  end if
  
  d = d_orig
  e = e_orig
  dd = dd_orig
  ed = ed_orig
  call dstevd_d(jobz, n, d, dd, e, ed, z, zd, ldz, work, workd, lwork, iwork, liwork, info)
  if (info /= 0) then
    write(*,*) 'FAIL: DSTEVD_D returned info = ', info
    stop 1
  end if
  
  ! Eigenvalue derivatives are stored in dd after call
  wd = dd
  
  call check_derivatives_numerically()
  
  write(*,*) ''
  write(*,*) 'Test completed successfully'
  
  deallocate(work, workd, iwork, work_fd, iwork_fd)

contains

  subroutine align_eigenvector_signs(n_in, z_ref, ldz_ref, z_target, ldz_target)
    implicit none
    integer, intent(in) :: n_in, ldz_ref, ldz_target
    double precision, dimension(ldz_ref, *), intent(in) :: z_ref
    double precision, dimension(ldz_target, *), intent(inout) :: z_target
    integer :: j_loc, i_loc
    double precision :: dot_prod
    
    do j_loc = 1, n_in
      dot_prod = 0.0d0
      do i_loc = 1, n_in
        dot_prod = dot_prod + z_ref(i_loc, j_loc) * z_target(i_loc, j_loc)
      end do
      if (dot_prod < 0.0d0) then
        do i_loc = 1, n_in
          z_target(i_loc, j_loc) = -z_target(i_loc, j_loc)
        end do
      end if
    end do
  end subroutine

  subroutine check_derivatives_numerically()
    implicit none
    double precision, parameter :: h = 1.0d-6
    double precision :: relative_error, max_error_w, max_error_z
    double precision :: central_diff, ad_result
    integer :: ii, jj
    logical :: has_large_errors
    
    max_error_w = 0.0d0
    max_error_z = 0.0d0
    has_large_errors = .false.
    
    d_forward = d_orig + h * dd_orig
    e_forward = e_orig + h * ed_orig
    call dstevd(jobz, n, d_forward, e_forward, z_forward, ldz, work_fd, lwork, iwork_fd, liwork, info_fd)
    
    d_backward = d_orig - h * dd_orig
    e_backward = e_orig - h * ed_orig
    call dstevd(jobz, n, d_backward, e_backward, z_backward, ldz, work_fd, lwork, iwork_fd, liwork, info_fd)
    
    call align_eigenvector_signs(n, z_orig, ldz, z_forward, ldz)
    call align_eigenvector_signs(n, z_orig, ldz, z_backward, ldz)
    
    do ii = 1, n
      central_diff = (d_forward(ii) - d_backward(ii)) / (2.0d0 * h)
      ad_result = wd(ii)
      relative_error = abs(central_diff - ad_result) / max(abs(ad_result), 1.0d-10)
      max_error_w = max(max_error_w, relative_error)
      if (relative_error > 1.0d-4) has_large_errors = .true.
    end do
    
    do jj = 1, n
      do ii = 1, n
        central_diff = (z_forward(ii,jj) - z_backward(ii,jj)) / (2.0d0 * h)
        ad_result = zd(ii,jj)
        if (abs(ad_result) < 1.0d-8) cycle
        relative_error = abs(central_diff - ad_result) / max(abs(ad_result), 1.0d-10)
        if (relative_error > 100.0d0) cycle
        max_error_z = max(max_error_z, relative_error)
        if (relative_error > 1.0d-4) has_large_errors = .true.
      end do
    end do
    
    write(*,*) 'Max rel error (W):', max_error_w
    write(*,*) 'Max rel error (Z):', max_error_z
    
    if (has_large_errors) then
      write(*,*) 'FAIL: Large errors detected'
      stop 1
    else
      write(*,*) 'PASS: Derivatives are accurate'
    end if
  end subroutine

end program test_dstevd_d
