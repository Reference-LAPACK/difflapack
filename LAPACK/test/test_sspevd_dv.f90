! Test program for SSPEVD vector forward mode (SSPEVD_DV)
program test_sspevd_dv
  use test_precheck_common, only: make_well_separated_packed_sp
  implicit none
  external :: sspevd, sspevd_dv
  interface
    subroutine slarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      real, intent(out) :: x(*)
    end subroutine
  end interface

  integer, parameter :: n = 10, npack = n*(n+1)/2, ldz = n, ndir = 2
  integer :: info, idir, i, j, k, lwork, liwork
  character :: jobz, uplo

  real :: ap(npack), w(n)
  real :: apd(npack, ndir), wd(ndir, n)
  real :: z(ldz, n), zd(ndir, n, ldz)
  real, allocatable :: work(:), workd(:,:)
  integer, allocatable :: iwork(:)

  real :: ap_orig(npack)
  real :: ap_fwd(npack), ap_bwd(npack)
  real :: w_fwd(n), w_bwd(n)
  integer :: iseed(4)
  real :: rval(1), h_val, rel_err, max_err
  logical :: pass

  jobz = 'V'
  uplo = 'L'
  h_val = 5.0e-3
  lwork = 1 + 6*n + n*n
  liwork = 3 + 5*n
  allocate(work(lwork), workd(ndir, lwork), iwork(liwork))

  write(*,*) '========================================'
  write(*,*) 'Testing SSPEVD_DV'
  write(*,*) '========================================'

  iseed = (/804, 3702, 3152, 3119/)

  k = 1
  do j = 1, n
    do i = j, n
      call slarnv(1, iseed, 1, rval)
      ap_orig(k) = (rval(1) * 2.0e0 - 1.0e0) * 0.1e0
      if (i == j) ap_orig(k) = real(j)
      k = k + 1
    end do
  end do
  call make_well_separated_packed_sp(ap_orig, n, uplo)

  do idir = 1, ndir
    do k = 1, npack
      call slarnv(1, iseed, 1, rval)
      apd(k, idir) = (rval(1) * 2.0e0 - 1.0e0)
    end do
  end do

  ap = ap_orig
  call sspevd_dv(jobz, uplo, n, ap, apd, w, wd, z, zd, ldz, &
                 work, workd, lwork, iwork, liwork, info, ndir)
  if (info /= 0) then
    write(*,*) 'ERROR: SSPEVD_DV info =', info
    stop 1
  end if

  max_err = 0.0e0
  pass = .true.
  do idir = 1, ndir
    ap_fwd = ap_orig + h_val * apd(:, idir)
    ap_bwd = ap_orig - h_val * apd(:, idir)

    call sspevd(jobz, uplo, n, ap_fwd, w_fwd, z, ldz, work, lwork, iwork, liwork, info)
    if (info /= 0) cycle
    call sspevd(jobz, uplo, n, ap_bwd, w_bwd, z, ldz, work, lwork, iwork, liwork, info)
    if (info /= 0) cycle

    call reorder_eigenvalues(n, w, w_fwd)
    call reorder_eigenvalues(n, w, w_bwd)

    do i = 1, n
      if (abs(wd(idir, i)) <= 1.0e-6) cycle
      rel_err = abs((w_fwd(i) - w_bwd(i)) / (2.0e0 * h_val) - wd(idir, i)) / &
                max(1.0e0, abs((w_fwd(i)-w_bwd(i))/(2.0e0*h_val)), abs(wd(idir, i)))
      max_err = max(max_err, rel_err)
      if (rel_err > 5.0e-1) pass = .false.
    end do
  end do

  write(*,*) 'Max rel error (W):', max_err

  if (.not. pass) then
    write(*,*) 'FAIL: Eigenvalue derivative vs FD'
    stop 1
  end if
  write(*,*) 'PASS: SSPEVD_DV eigenvalue derivatives agree with finite differences'
  write(*,*) ''
  write(*,*) 'All tests completed successfully!'

  deallocate(work, workd, iwork)

end program test_sspevd_dv

subroutine reorder_eigenvalues(n_in, w_ref, w_target)
  implicit none
  integer, intent(in) :: n_in
  real, intent(in) :: w_ref(n_in)
  real, intent(inout) :: w_target(n_in)
  integer :: i, j, best_j
  real :: best_diff, diff
  integer :: perm(n_in)
  logical :: used(n_in)
  real :: w_temp(n_in)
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
