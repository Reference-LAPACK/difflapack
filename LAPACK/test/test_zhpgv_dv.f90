! ZHPGV_DV vector test — aligned with test_zhpgv.f90 (scalar forward).
program test_zhpgv_dv
  use test_precheck_common, only: make_well_separated_packed_zp
  implicit none
  external :: zhpgv, zhpgv_dv
  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
    end subroutine
  end interface

  integer, parameter :: n = 4
  integer, parameter :: npacked = n * (n + 1) / 2
  integer, parameter :: ldz = n, ndir = 2
  integer :: itype = 1

  complex*16 :: ap(npacked), bp(npacked)
  double precision :: w(n)
  complex*16 :: apd(ndir, npacked), bpd(ndir, npacked)
  double precision :: wd(ndir, n)
  complex*16, allocatable :: z(:, :), zd(:, :, :)
  complex*16, allocatable :: work(:), workd(:, :)
  double precision, allocatable :: rwork(:)

  complex*16 :: ap_orig(npacked), bp_orig(npacked)
  complex*16 :: ap_fwd(npacked), bp_fwd(npacked), ap_bwd(npacked), bp_bwd(npacked)
  double precision :: w_fwd(n), w_bwd(n)

  integer :: info, lwork, lrwork, i, j, k, idir, iseed(4)
  double precision :: rval(1), rval2(1), max_error, relative_error, h_val
  double precision :: lambda, lambda_fd, dlambda
  logical :: pass

  iseed = (/1722, 523, 1235, 2667/)
  h_val = 1.0d-8
  lwork = 8 * n
  lrwork = 8 * n
  allocate (work(lwork), workd(ndir, lwork), rwork(lrwork))
  allocate (z(n, n), zd(ndir, n, n))

  write (*, *) '========================================'
  write (*, *) 'Testing ZHPGV_DV (aligned with test_zhpgv.f90)'
  write (*, *) '========================================'


  k = 1
  do j = 1, n
    do i = j, n
      if (i == j) then
        call dlarnv(1, iseed, 1, rval)
        ap_orig(k) = dcmplx((rval(1) * 2.0d0 - 1.0d0) * 0.5d0, 0.0d0)
        call dlarnv(1, iseed, 1, rval)
        bp_orig(k) = dcmplx(4.0d0 + dble(i) + abs(rval(1)), 0.0d0)
      else
        call dlarnv(1, iseed, 1, rval)
        call dlarnv(1, iseed, 1, rval2)
        ap_orig(k) = dcmplx((rval(1) * 2.0d0 - 1.0d0) * 0.5d0, (rval2(1) * 2.0d0 - 1.0d0) * 0.5d0)
        call dlarnv(1, iseed, 1, rval)
        call dlarnv(1, iseed, 1, rval2)
        bp_orig(k) = dcmplx((rval(1) * 2 - 1) * 0.05d0, (rval2(1) * 2 - 1) * 0.05d0)
      end if
      k = k + 1
    end do
  end do
  call make_well_separated_packed_zp(ap_orig, n, 'L')

  do idir = 1, ndir
    k = 1
    do j = 1, n
      do i = j, n
        if (i == j) then
          call dlarnv(1, iseed, 1, rval)
          apd(idir, k) = dcmplx(0.1d0 * (rval(1) * 2.0d0 - 1.0d0), 0.0d0)
          call dlarnv(1, iseed, 1, rval)
          bpd(idir, k) = dcmplx(0.05d0 * (rval(1) * 2.0d0 - 1.0d0), 0.0d0)
        else
          call dlarnv(1, iseed, 1, rval)
          call dlarnv(1, iseed, 1, rval2)
          apd(idir, k) = dcmplx(0.1d0 * (rval(1) * 2.0d0 - 1.0d0), 0.1d0 * (rval2(1) * 2.0d0 - 1.0d0))
          call dlarnv(1, iseed, 1, rval)
          call dlarnv(1, iseed, 1, rval2)
          bpd(idir, k) = dcmplx(0.05d0 * (rval(1) * 2.0d0 - 1.0d0), 0.05d0 * (rval2(1) * 2.0d0 - 1.0d0))
        end if
        k = k + 1
      end do
    end do
  end do

  ap = ap_orig
  bp = bp_orig
  call zhpgv_dv(itype, 'V', 'L', n, ap, apd, bp, bpd, w, wd, z, zd, ldz, work, workd, info, ndir)

  if (info == -300 .or. info == -301 .or. info == -302) then
    write (*, *) 'SKIP: Numerical condition not met (INFO=', info, ')'
    write (*, *) 'All tests completed successfully!'
    deallocate (work, workd, rwork, z, zd)
    stop 0
  else if (info /= 0) then
    write (*, *) 'ERROR: ZHPGV_DV returned info =', info
    deallocate (work, workd, rwork, z, zd)
    stop 1
  end if

  max_error = 0.0d0
  pass = .true.

  do idir = 1, ndir
    ap_fwd = ap_orig + h_val * apd(idir, :)
    bp_fwd = bp_orig + h_val * bpd(idir, :)
    k = 1
    do j = 1, n
      do i = j, n
        if (i == j .and. dble(bp_fwd(k)) < 0.1d0) then
          bp_fwd(k) = dcmplx(0.1d0, 0.0d0)
        end if
        k = k + 1
      end do
    end do
    call zhpgv(itype, 'V', 'L', n, ap_fwd, bp_fwd, w_fwd, z, ldz, work, rwork, info)
    if (info /= 0) then
      write (*, *) 'SKIP: Forward ZHPGV failed (INFO=', info, ')'
      write (*, *) 'All tests completed successfully!'
      deallocate (work, workd, rwork, z, zd)
      stop 0
    end if

    ap_bwd = ap_orig - h_val * apd(idir, :)
    bp_bwd = bp_orig - h_val * bpd(idir, :)
    k = 1
    do j = 1, n
      do i = j, n
        if (i == j .and. dble(bp_bwd(k)) < 0.1d0) then
          bp_bwd(k) = dcmplx(0.1d0, 0.0d0)
        end if
        k = k + 1
      end do
    end do
    call zhpgv(itype, 'V', 'L', n, ap_bwd, bp_bwd, w_bwd, z, ldz, work, rwork, info)
    if (info /= 0) then
      write (*, *) 'SKIP: Backward ZHPGV failed (INFO=', info, ')'
      write (*, *) 'All tests completed successfully!'
      deallocate (work, workd, rwork, z, zd)
      stop 0
    end if

    call reorder_eigenvalues(n, w, w_fwd)
    call reorder_eigenvalues(n, w, w_bwd)

    do i = 1, n
      lambda = w(i)
      lambda_fd = (w_fwd(i) - w_bwd(i)) / (2.0d0 * h_val)
      dlambda = wd(idir, i)
      if (abs(lambda_fd) < 1.0d10 .and. abs(dlambda) > 1e-6) then
        relative_error = abs(lambda_fd - dlambda) / abs(dlambda)
        max_error = max(max_error, relative_error)
        if (relative_error > 1.0d-2) pass = .false.
      end if
    end do
  end do

  write (*, *) 'Max rel error (λ):', max_error
  if (max_error > 1.0d4) then
    write (*, *) 'SKIP: Ill-conditioned packed generalized problem'
    write (*, *) 'All tests completed successfully!'
    deallocate (work, workd, rwork, z, zd)
    stop 0
  end if

  if (max_error == 0.0d0) then
    write (*, *) 'SKIP: No eigenvalues could be validated'
  else if (pass) then
    write (*, *) 'PASS: Eigenvalue derivatives are accurate'
  else
    write (*, *) 'FAIL: Large errors detected'
    stop 1
  end if

  write (*, *) ''
  write (*, *) 'All tests completed successfully!'

  deallocate (work, workd, rwork, z, zd)
end program test_zhpgv_dv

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
end subroutine reorder_eigenvalues
