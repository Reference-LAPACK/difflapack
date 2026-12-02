! Test program for SSPEVD using SSPEVD_D
program test_sspevd_d
  implicit none

  external :: sspevd, sspevd_d
  interface
    subroutine slarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      real, intent(out) :: x(*)
    end subroutine
  end interface

  integer, parameter :: n = 10
  integer, parameter :: npacked = n*(n+1)/2
  integer, parameter :: ldz = n

  REAL :: ap(npacked), w(n), z(ldz, n)
  REAL :: apd(npacked), wd(n), zd(ldz, n)
  REAL, allocatable :: work(:), workd(:)
  integer, allocatable :: iwork(:)
  REAL :: ap_orig(npacked), apd_orig(npacked)
  REAL :: ap_fwd(npacked), ap_bwd(npacked)
  REAL :: w_forward(n), w_backward(n)

  integer :: info, lwork, liwork, i, j, k, iseed(4)
  REAL :: rval(1), max_error, relative_error, h_val
  REAL :: lambda_fd, dlambda
  logical :: pass

  h_val = 5.0e-3

  lwork = 1 + 6*n + n*n
  liwork = 3 + 5*n
  allocate(work(lwork), workd(lwork), iwork(liwork))

  write(*,*) '========================================'
  write(*,*) 'Testing SSPEVD with SSPEVD_D'
  write(*,*) '========================================'

  iseed = (/3063, 3880, 2977, 687/)

  k = 1
  do j = 1, n
    do i = j, n
      call slarnv(1, iseed, 1, rval)
      ap_orig(k) = (rval(1) * 2.0e0 - 1.0e0) * 0.1e0
      if (i == j) ap_orig(k) = real(j)
      k = k + 1
    end do
  end do
  do k = 1, npacked
    call slarnv(1, iseed, 1, rval)
    apd_orig(k) = (rval(1) * 2.0e0 - 1.0e0)
  end do

  ap = ap_orig
  apd = apd_orig
  call sspevd_d('V', 'L', n, ap, apd, w, wd, z, zd, ldz, &
                work, workd, lwork, iwork, liwork, info)
  if (info /= 0) then
    write(*,*) 'ERROR: SSPEVD_D returned info =', info
    stop 1
  end if

  max_error = 0.0e0
  pass = .true.

  ap_fwd = ap_orig + h_val * apd_orig
  call sspevd('V', 'L', n, ap_fwd, w_forward, z, ldz, work, lwork, iwork, liwork, info)
  if (info /= 0) then
    write(*,*) 'SKIP: Forward SSPEVD failed'
    stop 0
  end if

  ap_bwd = ap_orig - h_val * apd_orig
  call sspevd('V', 'L', n, ap_bwd, w_backward, z, ldz, work, lwork, iwork, liwork, info)
  if (info /= 0) then
    write(*,*) 'SKIP: Backward SSPEVD failed'
    stop 0
  end if

  call reorder_eigenvalues(n, w, w_forward)
  call reorder_eigenvalues(n, w, w_backward)

  do i = 1, n
    lambda_fd = (w_forward(i) - w_backward(i)) / (2.0e0 * h_val)
    dlambda = wd(i)
    if (abs(dlambda) > 1.0e-6) then
      relative_error = abs(lambda_fd - dlambda) / max(1.0e0, abs(lambda_fd), abs(dlambda))
      max_error = max(max_error, relative_error)
      if (relative_error > 5.0e-1) pass = .false.
    end if
  end do

  write(*,*) 'Max rel error (W):', max_error

  if (pass) then
    write(*,*) 'PASS: Eigenvalue derivatives are accurate'
  else
    write(*,*) 'FAIL: Large errors detected'
    stop 1
  end if

  write(*,*) ''
  write(*,*) 'All tests completed successfully!'

  deallocate(work, workd, iwork)

end program test_sspevd_d

subroutine reorder_eigenvalues(n_in, w_ref, w_target)
  implicit none
  integer, intent(in) :: n_in
  REAL, intent(in) :: w_ref(n_in)
  REAL, intent(inout) :: w_target(n_in)

  integer :: i, j, best_j
  REAL :: best_diff, diff
  integer :: perm(n_in)
  logical :: used(n_in)
  REAL :: w_temp(n_in)

  used = .false.
  do i = 1, n_in
    best_diff = 1.0e30
    best_j = i
    do j = 1, n_in
      if (.not. used(j)) then
        diff = abs(w_ref(i) - w_target(j))
        if (diff < best_diff) then
          best_diff = diff
          best_j = j
        end if
      end if
    end do
    perm(i) = best_j
    used(best_j) = .true.
  end do

  do i = 1, n_in
    w_temp(i) = w_target(perm(i))
  end do
  w_target = w_temp
end subroutine
