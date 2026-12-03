! Test program for SSTEBZ using SSTEBZ_D for derivatives
! SSTEBZ computes eigenvalues only (no eigenvectors) by bisection

program test_sstebz_d
  use test_precheck_common, only: make_well_separated_tridiag_sp
  implicit none
  
  external :: sstebz, sstebz_d
  interface
    subroutine slarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      real, intent(out) :: x(*)
    end subroutine
  end interface
  
  integer, parameter :: n = 4
  
  character :: range, order
  integer :: info, info_fd, m, m_fd, nsplit, nsplit_fd
  integer :: il, iu
  real :: vl, vu, abstol
  
  real :: d(n), e(n-1), w(n)
  real :: dd(n), ed(n-1), wd(n)
  real :: work(4*n), workd(4*n)
  integer :: iwork(3*n), iblock(n), isplit(n)
  integer :: iblock_fd(n), isplit_fd(n)
  
  real :: d_orig(n), e_orig(n-1)
  real :: dd_orig(n), ed_orig(n-1)
  
  real :: w_forward(n), w_backward(n)
  real :: work_fd(4*n)
  integer :: iwork_fd(3*n)
  
  integer :: i
  integer :: iseed(4)
  
  range = 'A'  ! All eigenvalues
  order = 'B'  ! Order by block
  vl = 0.0e0
  vu = 0.0e0
  il = 0
  iu = 0
  abstol = 0.0e0
  
  iseed = (/955, 2584, 2999, 1445/)
  
  ! Initialize random tridiagonal matrix
  do i = 1, n
    call slarnv(1, iseed, 1, d_orig(i))
    d_orig(i) = d_orig(i) * 2.0e0 - 1.0e0
  end do
  do i = 1, n-1
    call slarnv(1, iseed, 1, e_orig(i))
    e_orig(i) = e_orig(i) * 2.0e0 - 1.0e0
  end do
  call make_well_separated_tridiag_sp(d_orig, e_orig, n)
  
  ! Initialize random perturbation direction
  do i = 1, n
    call slarnv(1, iseed, 1, dd_orig(i))
    dd_orig(i) = dd_orig(i) * 2.0e0 - 1.0e0
  end do
  do i = 1, n-1
    call slarnv(1, iseed, 1, ed_orig(i))
    ed_orig(i) = ed_orig(i) * 2.0e0 - 1.0e0
  end do
  
  write(*,*) '========================================'
  write(*,*) 'Testing SSTEBZ with SSTEBZ_D'
  write(*,*) '(Eigenvalues only by bisection)'
  write(*,*) '========================================'
  
  ! Call SSTEBZ_D
  d = d_orig
  e = e_orig
  dd = dd_orig
  ed = ed_orig
  call sstebz_d(range, order, n, vl, vu, il, iu, abstol, d, dd, e, ed, &
                m, nsplit, w, wd, iblock, isplit, work, workd, iwork, info)
  if (info /= 0) then
    write(*,*) 'FAIL: SSTEBZ_D returned info = ', info
    stop 1
  end if
  
  write(*,*) 'Number of eigenvalues found:', m
  
  call check_derivatives_numerically()
  
  write(*,*) 'Test completed successfully'

contains

  subroutine check_derivatives_numerically()
    implicit none
    real, parameter :: h = 1.0e-3
    real :: relative_error, max_error_w, central_diff, ad_result
    integer :: ii
    logical :: has_large_errors
    
    max_error_w = 0.0e0
    has_large_errors = .false.
    
    ! Forward perturbation
    call sstebz(range, order, n, vl, vu, il, iu, abstol, &
                d_orig + h * dd_orig, e_orig + h * ed_orig, &
                m_fd, nsplit_fd, w_forward, iblock_fd, isplit_fd, work_fd, iwork_fd, info_fd)
    
    ! Backward perturbation
    call sstebz(range, order, n, vl, vu, il, iu, abstol, &
                d_orig - h * dd_orig, e_orig - h * ed_orig, &
                m_fd, nsplit_fd, w_backward, iblock_fd, isplit_fd, work_fd, iwork_fd, info_fd)
    
    write(*,*) ''
    write(*,*) 'Eigenvalue derivative comparison:'
    do ii = 1, m
      central_diff = (w_forward(ii) - w_backward(ii)) / (2.0e0 * h)
      ad_result = wd(ii)
      relative_error = abs(central_diff - ad_result) / max(abs(ad_result), 1.0e-10)
      max_error_w = max(max_error_w, relative_error)
      if (relative_error > 5.0e-2) has_large_errors = .true.
    end do
    
    write(*,*) 'Max rel error (eigenvalues):', max_error_w
    
    if (has_large_errors) then
      write(*,*) 'FAIL: Large errors detected'
      stop 1
    else
      write(*,*) 'PASS: Derivatives are accurate'
    end if
  end subroutine

end program test_sstebz_d
