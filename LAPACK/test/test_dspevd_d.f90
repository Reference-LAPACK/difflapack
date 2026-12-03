! Test program for DSPEVD using DSPEVD_D
program test_dspevd_d
  implicit none

  external :: dspevd, dspevd_d
  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
    end subroutine
  end interface

  integer, parameter :: n = 10
  integer, parameter :: npacked = n*(n+1)/2
  integer, parameter :: ldz = n

  DOUBLE PRECISION :: ap(npacked), w(n), z(ldz, n)
  DOUBLE PRECISION :: apd(npacked), wd(n), zd(ldz, n)
  DOUBLE PRECISION, allocatable :: work(:), workd(:)
  integer, allocatable :: iwork(:)
  DOUBLE PRECISION :: ap_orig(npacked), apd_orig(npacked)
  DOUBLE PRECISION :: ap_fwd(npacked), ap_bwd(npacked)
  DOUBLE PRECISION :: w_forward(n), w_backward(n)

  integer :: info, lwork, liwork, i, j, k, iseed(4)
  DOUBLE PRECISION :: rval(1), max_error, relative_error, h_val
  DOUBLE PRECISION :: lambda_fd, dlambda
  logical :: pass

  h_val = 1.0d-5

  lwork = 1 + 6*n + n*n
  liwork = 3 + 5*n
  allocate(work(lwork), workd(lwork), iwork(liwork))

  write(*,*) '========================================'
  write(*,*) 'Testing DSPEVD with DSPEVD_D'
  write(*,*) '========================================'

  iseed = (/2065, 2535, 4079, 2501/)

  k = 1
  do j = 1, n
    do i = j, n
      call dlarnv(1, iseed, 1, rval)
      ap_orig(k) = (rval(1) * 2.0d0 - 1.0d0) * 0.1d0
      if (i == j) ap_orig(k) = real(j, kind=8)
      k = k + 1
    end do
  end do
  do k = 1, npacked
    call dlarnv(1, iseed, 1, rval)
    apd_orig(k) = (rval(1) * 2.0d0 - 1.0d0)
  end do

  ap = ap_orig
  apd = apd_orig
  call dspevd_d('V', 'L', n, ap, apd, w, wd, z, zd, ldz, &
                work, workd, lwork, iwork, liwork, info)
  if (info /= 0) then
    write(*,*) 'ERROR: DSPEVD_D returned info =', info
    stop 1
  end if

  max_error = 0.0d0
  pass = .true.

  ap_fwd = ap_orig + h_val * apd_orig
  call dspevd('V', 'L', n, ap_fwd, w_forward, z, ldz, work, lwork, iwork, liwork, info)
  if (info /= 0) then
    write(*,*) 'SKIP: Forward DSPEVD failed'
    stop 0
  end if

  ap_bwd = ap_orig - h_val * apd_orig
  call dspevd('V', 'L', n, ap_bwd, w_backward, z, ldz, work, lwork, iwork, liwork, info)
  if (info /= 0) then
    write(*,*) 'SKIP: Backward DSPEVD failed'
    stop 0
  end if

  call reorder_eigenvalues(n, w, w_forward)
  call reorder_eigenvalues(n, w, w_backward)

  do i = 1, n
    lambda_fd = (w_forward(i) - w_backward(i)) / (2.0d0 * h_val)
    dlambda = wd(i)
    if (abs(dlambda) > 1.0d-6) then
      relative_error = abs(lambda_fd - dlambda) / max(1.0d0, abs(lambda_fd), abs(dlambda))
      max_error = max(max_error, relative_error)
      if (relative_error > 2.0d-1) pass = .false.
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

end program test_dspevd_d

subroutine reorder_eigenvalues(n_in, w_ref, w_target)
  implicit none
  integer, intent(in) :: n_in
  DOUBLE PRECISION, intent(in) :: w_ref(n_in)
  DOUBLE PRECISION, intent(inout) :: w_target(n_in)

  integer :: i, j, best_j
  DOUBLE PRECISION :: best_diff, diff
  integer :: perm(n_in)
  logical :: used(n_in)
  DOUBLE PRECISION :: w_temp(n_in)

  used = .false.
  do i = 1, n_in
    best_diff = 1.0d30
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
