! Test program for DSPEV vector forward mode (DSPEV_DV)
program test_dspev_dv
  use test_precheck_common, only: make_well_separated_packed_dp
  implicit none
  external :: dspev, dspev_dv
  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
    end subroutine
  end interface

  integer, parameter :: n = 10, npack = n*(n+1)/2, ldz = n, ndir = 2
  integer :: info, idir, i, j, k
  character :: jobz, uplo

  double precision :: ap(npack), w(n)
  double precision :: apd(npack, ndir), wd(ndir, n)
  double precision :: z(ldz, n), zd(ndir, n, ldz)
  double precision :: work(3*n), workd(ndir, 3*n)

  double precision :: ap_orig(npack)
  double precision :: ap_fwd(npack), ap_bwd(npack)
  double precision :: w_fwd(n), w_bwd(n)
  integer :: iseed(4)
  double precision :: rval(1), h_val, rel_err, max_err
  logical :: pass

  jobz = 'V'
  uplo = 'L'
  h_val = 1.0d-5

  write(*,*) '========================================'
  write(*,*) 'Testing DSPEV_DV'
  write(*,*) '========================================'

  iseed = (/2531, 1611, 921, 415/)

  k = 1
  do j = 1, n
    do i = j, n
      call dlarnv(1, iseed, 1, rval)
      ap_orig(k) = (rval(1) * 2.0d0 - 1.0d0) * 0.1d0
      if (i == j) ap_orig(k) = real(j, kind=8)
      k = k + 1
    end do
  end do
  call make_well_separated_packed_dp(ap_orig, n, uplo)

  do idir = 1, ndir
    do k = 1, npack
      call dlarnv(1, iseed, 1, rval)
      apd(k, idir) = (rval(1) * 2.0d0 - 1.0d0)
    end do
  end do

  ap = ap_orig
  call dspev_dv(jobz, uplo, n, ap, apd, w, wd, z, zd, ldz, &
                work, workd, info, ndir)
  if (info /= 0) then
    write(*,*) 'ERROR: DSPEV_DV info =', info
    stop 1
  end if

  max_err = 0.0d0
  pass = .true.
  do idir = 1, ndir
    ap_fwd = ap_orig + h_val * apd(:, idir)
    ap_bwd = ap_orig - h_val * apd(:, idir)

    call dspev(jobz, uplo, n, ap_fwd, w_fwd, z, ldz, work, info)
    if (info /= 0) cycle
    call dspev(jobz, uplo, n, ap_bwd, w_bwd, z, ldz, work, info)
    if (info /= 0) cycle

    call reorder_eigenvalues(n, w, w_fwd)
    call reorder_eigenvalues(n, w, w_bwd)

    do i = 1, n
      if (abs(wd(idir, i)) <= 1.0d-7) cycle
      rel_err = abs((w_fwd(i) - w_bwd(i)) / (2.0d0 * h_val) - wd(idir, i)) / &
                max(1.0d0, abs((w_fwd(i)-w_bwd(i))/(2.0d0*h_val)), abs(wd(idir, i)))
      max_err = max(max_err, rel_err)
      if (rel_err > 2.0d-1) pass = .false.
    end do
  end do

  write(*,*) 'Max rel error (W):', max_err

  if (.not. pass) then
    write(*,*) 'FAIL: Eigenvalue derivative vs FD'
    stop 1
  end if
  write(*,*) 'PASS: DSPEV_DV eigenvalue derivatives agree with finite differences'
  write(*,*) ''
  write(*,*) 'All tests completed successfully!'

end program test_dspev_dv

subroutine reorder_eigenvalues(n_in, w_ref, w_target)
  implicit none
  integer, intent(in) :: n_in
  double precision, intent(in) :: w_ref(n_in)
  double precision, intent(inout) :: w_target(n_in)
  integer :: i, j, best_j
  double precision :: best_diff, diff
  integer :: perm(n_in)
  logical :: used(n_in)
  double precision :: w_temp(n_in)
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
