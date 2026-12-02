! Test program for SSTEIN using SSTEIN_D
! Computes eigenvectors given eigenvalues
program test_sstein_d
  implicit none
  
  integer, parameter :: n = 4
  integer, parameter :: ldz = n
  
  REAL :: d(n), e(n-1), w(n), z(ldz, n)
  REAL :: dd(n), ed(n-1), wd(n), zd(ldz, n)
  REAL, allocatable :: work(:), workd(:)
  integer, allocatable :: iwork(:), ifailv(:)
  
  REAL :: d_orig(n), e_orig(n-1), w_orig(n)
  REAL :: dd_orig(n), ed_orig(n-1), wd_orig(n)
  REAL :: z_orig(ldz, n)
  
  REAL :: d_fwd(n), e_fwd(n-1), w_fwd(n), z_fwd(ldz, n)
  REAL :: d_bwd(n), e_bwd(n-1), w_bwd(n), z_bwd(ldz, n)
  
  integer :: info, m, nsplit, lwork, liwork
  integer :: iblock(n), isplit(n)
  integer :: i, j, iseed(4)
  REAL :: z_fd, z_ad
  REAL :: rval(1), max_error, relative_error, h_val
  logical :: pass
  interface
    subroutine slarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      real, intent(out) :: x(*)
    end subroutine
  end interface
  
  h_val = 1.0e-3
  ! SSTEBZ: WORK(4*N), IWORK(3*N); SSTEIN: WORK(5*N), IWORK(N) — allocate maxima.
  lwork = 5 * n
  liwork = 3 * n
  allocate(work(lwork), workd(lwork))
  allocate(iwork(liwork), ifailv(n))
  
  write(*,*) '========================================'
  write(*,*) 'Testing SSTEIN with SSTEIN_D'
  write(*,*) '========================================'
  
  iseed = (/1318, 1076, 407, 2803/)
  
  ! Structured symmetric tridiagonal (same family as test_sstein.f90): separated diagonal,
  ! mild off-diagonal; small random tangent directions dd, ed.
  do i = 1, n
    d_orig(i) = 2.0e0 + 0.5e0 * real(i - 1)
    call slarnv(1, iseed, 1, rval)
    dd_orig(i) = 0.02e0 * (rval(1) * 2.0e0 - 1.0e0)
  end do
  do i = 1, n-1
    e_orig(i) = 0.1e0
    call slarnv(1, iseed, 1, rval)
    ed_orig(i) = 0.02e0 * (rval(1) * 2.0e0 - 1.0e0)
  end do
  
  ! First compute eigenvalues using SSTEBZ
  call sstebz('A', 'B', n, 0.0e0, 0.0e0, 0, 0, 0.0e0, d_orig, e_orig, &
              m, nsplit, w_orig, iblock, isplit, work, iwork, info)
  
  if (info /= 0) then
    write(*,*) 'ERROR: SSTEBZ failed (INFO=', info, ')'
    stop 1
  end if
  
  ! Placeholder wd (not used in SSTEIN_D for dZ); API parity with driver.
  do i = 1, n
    call slarnv(1, iseed, 1, rval)
    wd_orig(i) = 0.02e0 * (rval(1) * 2.0e0 - 1.0e0)
  end do
  
  ! Call derivative routine
  d = d_orig
  e = e_orig
  w = w_orig
  dd = dd_orig
  ed = ed_orig
  wd = wd_orig
  
  call sstein_d(n, d, dd, e, ed, m, w, wd, iblock, isplit, &
                z, zd, ldz, work, workd, iwork, ifailv, info)
  
  if (info /= 0) then
    write(*,*) 'ERROR: SSTEIN_D returned info =', info
    stop 1
  end if
  
  ! Finite difference validation
  max_error = 0.0
  pass = .true.
  
  ! Forward / backward: perturb (D,E) only. SSTEIN_D does not use wd in dZ (see sstein_giles_d.f90).
  ! Forward perturbation
  d_fwd = d_orig + h_val * dd_orig
  e_fwd = e_orig + h_val * ed_orig
  w_fwd = w_orig
  call sstein(n, d_fwd, e_fwd, m, w_fwd, iblock, isplit, &
              z_fwd, ldz, work, iwork, ifailv, info)
  
  ! Backward perturbation
  d_bwd = d_orig - h_val * dd_orig
  e_bwd = e_orig - h_val * ed_orig
  w_bwd = w_orig
  call sstein(n, d_bwd, e_bwd, m, w_bwd, iblock, isplit, &
              z_bwd, ldz, work, iwork, ifailv, info)
  
  ! Inverse iteration can flip eigenvector sign between solves — align columns for FD.
  do i = 1, m
    if (dot_product(z_fwd(:, i), z_bwd(:, i)) < 0.0e0) then
      z_bwd(:, i) = -z_bwd(:, i)
    end if
  end do
  
  ! Check eigenvector derivatives
  do i = 1, m
    do j = 1, n
      z_fd = (z_fwd(j,i) - z_bwd(j,i)) / (2.0 * h_val)
      z_ad = zd(j,i)
      if (abs(z_ad) > 1e-8) then
        relative_error = abs(z_fd - z_ad) / abs(z_ad)
        max_error = max(max_error, relative_error)
        if (relative_error > 5.0e-2) pass = .false.
      end if
    end do
  end do
  
  write(*,*) 'Max rel error (Z):', max_error
  
  if (pass) then
    write(*,*) 'PASS: Eigenvector derivatives are accurate'
  else
    write(*,*) 'FAIL: Large errors detected'
    stop 1
  end if
  
  write(*,*) ''
  write(*,*) 'All tests completed successfully!'
  
end program test_sstein_d
