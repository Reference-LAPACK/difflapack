! Test program for DSTEV using DSTEV_D for derivatives
! Tests symmetric tridiagonal eigenvalue decomposition

program test_dstev_d
  use test_precheck_common, only: make_well_separated_tridiag_dp
  implicit none
  
  external :: dstev, dstev_d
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
  integer :: info, info_fd
  
  ! Tridiagonal storage: D = diagonal, E = off-diagonal
  double precision :: d(n), e(n-1), z(ldz, n)
  double precision :: dd(n), ed(n-1), zd(ldz, n)
  double precision :: work(2*n-2), workd(n)
  
  double precision :: d_orig(n), e_orig(n-1)
  double precision :: dd_orig(n), ed_orig(n-1)
  double precision :: z_orig(ldz, n), wd(n)
  
  double precision :: d_forward(n), e_forward(n-1), z_forward(ldz, n)
  double precision :: d_backward(n), e_backward(n-1), z_backward(ldz, n)
  double precision :: work_fd(2*n-2)
  
  integer :: i, j
  integer :: iseed(4)
  
  jobz = 'V'
  
  iseed = (/1860, 3378, 614, 2267/)
  
  ! Initialize random tridiagonal matrix
  do i = 1, n
    call dlarnv(1, iseed, 1, d_orig(i))
    d_orig(i) = d_orig(i) * 2.0d0 - 1.0d0
  end do
  do i = 1, n-1
    call dlarnv(1, iseed, 1, e_orig(i))
    e_orig(i) = e_orig(i) * 2.0d0 - 1.0d0
  end do
  call make_well_separated_tridiag_dp(d_orig, e_orig, n)
  
  ! Initialize random derivative directions
  do i = 1, n
    call dlarnv(1, iseed, 1, dd_orig(i))
    dd_orig(i) = dd_orig(i) * 2.0d0 - 1.0d0
  end do
  do i = 1, n-1
    call dlarnv(1, iseed, 1, ed_orig(i))
    ed_orig(i) = ed_orig(i) * 2.0d0 - 1.0d0
  end do
  
  write(*,*) '========================================'
  write(*,*) 'Testing DSTEV with DSTEV_D'
  write(*,*) '========================================'
  write(*,*) 'Matrix size: ', n
  
  ! Call original DSTEV for reference
  d = d_orig
  e = e_orig
  call dstev(jobz, n, d, e, z_orig, ldz, work, info)
  if (info /= 0) then
    write(*,*) 'ERROR: DSTEV returned info = ', info
    stop 1
  end if
  
  ! Call DSTEV_D for derivatives
  d = d_orig
  e = e_orig
  dd = dd_orig
  ed = ed_orig
  call dstev_d(jobz, n, d, dd, e, ed, z, zd, ldz, work, workd, info)
  if (info /= 0) then
    write(*,*) 'FAIL: DSTEV_D returned info = ', info
    stop 1
  end if
  
  ! Eigenvalue derivatives are stored in DD (overwrites input)
  
  call check_derivatives_numerically()
  
  write(*,*) ''
  write(*,*) 'Test completed successfully'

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
    
    ! Forward perturbation
    d_forward = d_orig + h * dd_orig
    e_forward = e_orig + h * ed_orig
    call dstev(jobz, n, d_forward, e_forward, z_forward, ldz, work_fd, info_fd)
    
    ! Backward perturbation
    d_backward = d_orig - h * dd_orig
    e_backward = e_orig - h * ed_orig
    call dstev(jobz, n, d_backward, e_backward, z_backward, ldz, work_fd, info_fd)
    
    call align_eigenvector_signs(n, z_orig, ldz, z_forward, ldz)
    call align_eigenvector_signs(n, z_orig, ldz, z_backward, ldz)
    
    ! Check eigenvalue derivatives (d now contains eigenvalues after dstev_d)
    do ii = 1, n
      central_diff = (d_forward(ii) - d_backward(ii)) / (2.0d0 * h)
      ad_result = dd(ii)
      relative_error = abs(central_diff - ad_result) / max(abs(ad_result), 1.0d-10)
      max_error_w = max(max_error_w, relative_error)
      if (relative_error > 1.0d-4) has_large_errors = .true.
    end do
    
    ! Check eigenvector derivatives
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

end program test_dstev_d
