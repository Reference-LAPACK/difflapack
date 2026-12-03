! Test program for DSTEBZ using DSTEBZ_D for derivatives
! DSTEBZ computes eigenvalues only (no eigenvectors) by bisection

program test_dstebz_d
  use test_precheck_common, only: make_well_separated_tridiag_dp
  implicit none
  
  external :: dstebz, dstebz_d
  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
    end subroutine
  end interface
  
  integer, parameter :: n = 4
  
  character :: range, order
  integer :: info, info_fd, m, m_fd, nsplit, nsplit_fd
  integer :: il, iu
  double precision :: vl, vu, abstol
  
  double precision :: d(n), e(n-1), w(n)
  double precision :: dd(n), ed(n-1), wd(n)
  double precision :: work(4*n), workd(4*n)
  integer :: iwork(3*n), iblock(n), isplit(n)
  integer :: iblock_fd(n), isplit_fd(n)
  
  double precision :: d_orig(n), e_orig(n-1)
  double precision :: dd_orig(n), ed_orig(n-1)
  
  double precision :: w_forward(n), w_backward(n)
  double precision :: work_fd(4*n)
  integer :: iwork_fd(3*n)
  
  integer :: i
  integer :: iseed(4)
  
  range = 'A'  ! All eigenvalues
  order = 'B'  ! Order by block
  vl = 0.0d0
  vu = 0.0d0
  il = 0
  iu = 0
  abstol = 0.0d0
  
  iseed = (/3798, 162, 947, 1473/)
  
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
  
  ! Initialize random perturbation direction
  do i = 1, n
    call dlarnv(1, iseed, 1, dd_orig(i))
    dd_orig(i) = dd_orig(i) * 2.0d0 - 1.0d0
  end do
  do i = 1, n-1
    call dlarnv(1, iseed, 1, ed_orig(i))
    ed_orig(i) = ed_orig(i) * 2.0d0 - 1.0d0
  end do
  
  write(*,*) '========================================'
  write(*,*) 'Testing DSTEBZ with DSTEBZ_D'
  write(*,*) '(Eigenvalues only by bisection)'
  write(*,*) '========================================'
  
  ! Call DSTEBZ_D
  d = d_orig
  e = e_orig
  dd = dd_orig
  ed = ed_orig
  call dstebz_d(range, order, n, vl, vu, il, iu, abstol, d, dd, e, ed, &
                m, nsplit, w, wd, iblock, isplit, work, workd, iwork, info)
  if (info /= 0) then
    write(*,*) 'FAIL: DSTEBZ_D returned info = ', info
    stop 1
  end if
  
  write(*,*) 'Number of eigenvalues found:', m
  
  call check_derivatives_numerically()
  
  write(*,*) 'Test completed successfully'

contains

  subroutine check_derivatives_numerically()
    implicit none
    double precision, parameter :: h = 1.0d-6
    double precision :: relative_error, max_error_w, central_diff, ad_result
    integer :: ii
    logical :: has_large_errors
    
    max_error_w = 0.0d0
    has_large_errors = .false.
    
    ! Forward perturbation
    call dstebz(range, order, n, vl, vu, il, iu, abstol, &
                d_orig + h * dd_orig, e_orig + h * ed_orig, &
                m_fd, nsplit_fd, w_forward, iblock_fd, isplit_fd, work_fd, iwork_fd, info_fd)
    
    ! Backward perturbation
    call dstebz(range, order, n, vl, vu, il, iu, abstol, &
                d_orig - h * dd_orig, e_orig - h * ed_orig, &
                m_fd, nsplit_fd, w_backward, iblock_fd, isplit_fd, work_fd, iwork_fd, info_fd)
    
    write(*,*) ''
    write(*,*) 'Eigenvalue derivative comparison:'
    do ii = 1, m
      central_diff = (w_forward(ii) - w_backward(ii)) / (2.0d0 * h)
      ad_result = wd(ii)
      relative_error = abs(central_diff - ad_result) / max(abs(ad_result), 1.0d-10)
      max_error_w = max(max_error_w, relative_error)
      if (relative_error > 1.0d-4) has_large_errors = .true.
    end do
    
    write(*,*) 'Max rel error (eigenvalues):', max_error_w
    
    if (has_large_errors) then
      write(*,*) 'FAIL: Large errors detected'
      stop 1
    else
      write(*,*) 'PASS: Derivatives are accurate'
    end if
  end subroutine

end program test_dstebz_d
