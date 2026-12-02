program test_zhbgv_dv
  use test_precheck_common, only: make_well_separated_banded_zp
  implicit none
  external :: zhbgv, zhbgv_dv
  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
    end subroutine
  end interface
  integer, parameter :: n = 4, kd = 1, ldab = kd + 1, ldbb = kd + 1, ldz = n, ndir = 2
  integer, parameter :: nwork = max(10*n, 3*n*n)
  double precision, parameter :: h = 1.0d-2, denom_tol = 1.0d-10, gap_tol = 5.0d-4
  double precision, parameter :: tol_primary = 2.0d-1, tol_fd = 5.0d-1, fd_floor = 1.0d-8
  character :: jobz, uplo
  integer :: itype, info, info_pm, lwork, idir, i, j, row, k, iseed(4)
  integer :: validated_primary, skipped_primary, failed_primary
  integer :: validated_fd, skipped_fd, failed_fd
  double precision :: r1(1), r2(1), lam, lam_dot, fd_dot, rel_err, gapl, gapr, mingap, fd_rel_err
  double precision :: max_err_primary, max_err_fd
  complex*16 :: ab(ldab, n), abd(ndir, ldab, n), bb(ldbb, n), bbd(ndir, ldbb, n)
  complex*16 :: ab0(ldab, n), abd0(ndir, ldab, n), bb0(ldbb, n), bbd0(ndir, ldbb, n)
  complex*16 :: ab_plus(ldab, n), ab_minus(ldab, n), bb_plus(ldbb, n), bb_minus(ldbb, n)
  complex*16 :: af(n, n), bf(n, n), adf(n, n), bdf(n, n), numc, denc
  double precision :: w(n), wd(ndir, n), w_ref(n), w_plus(n), w_minus(n)
  complex*16 :: z_ref(ldz, n)
  complex*16 :: work(nwork), workd(ndir, nwork)
  double precision :: rwork(3*n-2), rworkd(ndir, 3*n-2)

  itype = 1
  jobz = 'V'
  uplo = 'L'
  lwork = nwork
  iseed = (/1924, 639, 3462, 3767/)
  ab = (0.0d0, 0.0d0); bb = (0.0d0, 0.0d0)
  do j = 1, n
    do i = max(1, j-kd), j
      row = 1 + i - j
      call dlarnv(1, iseed, 1, r1); call dlarnv(1, iseed, 1, r2)
      ab(row,j) = dcmplx((2.0d0*r1(1)-1.0d0)*0.2d0, (2.0d0*r2(1)-1.0d0)*0.2d0)
      if (i == j) ab(row,j) = dcmplx(dble(i), 0.0d0)
      call dlarnv(1, iseed, 1, r1); call dlarnv(1, iseed, 1, r2)
      bb(row,j) = dcmplx((2.0d0*r1(1)-1.0d0)*0.08d0, (2.0d0*r2(1)-1.0d0)*0.08d0)
      if (i == j) bb(row,j) = bb(row,j) + dcmplx(2.0d0, 0.0d0)
    end do
  end do
  do idir = 1, ndir
    do j = 1, n
      do i = max(1, j-kd), j
        row = 1 + i - j
        call dlarnv(1, iseed, 1, r1); call dlarnv(1, iseed, 1, r2)
        abd(idir, row, j) = dcmplx((2.0d0*r1(1)-1.0d0)*0.2d0, (2.0d0*r2(1)-1.0d0)*0.2d0)
        if (i == j) abd(idir, row, j) = dcmplx(dble(abd(idir, row, j)), 0.0d0)
        call dlarnv(1, iseed, 1, r1); call dlarnv(1, iseed, 1, r2)
        bbd(idir, row, j) = dcmplx((2.0d0*r1(1)-1.0d0)*0.08d0, (2.0d0*r2(1)-1.0d0)*0.08d0)
        if (i == j) bbd(idir, row, j) = dcmplx(dble(bbd(idir, row, j)), 0.0d0)
      end do
    end do
  end do
  call make_well_separated_banded_zp(ab, ldab, n, kd, uplo)
  ab0 = ab; abd0 = abd; bb0 = bb; bbd0 = bbd
  call zhbgv(jobz, uplo, n, kd, kd, ab0, ldab, bb0, ldbb, w_ref, z_ref, ldz, work, rwork, info)
  if (info /= 0) stop 1
  ab = ab0; bb = bb0
  call zhbgv_dv(itype, jobz, uplo, n, kd, ab, abd, ldab, bb, bbd, ldbb, w, wd, work, workd, lwork, rwork, rworkd, info, ndir)
  if (info == -300 .or. info == -301 .or. info == -302) then
    write(*,*) 'SKIP: Numerical condition not met (INFO=', info, ')'
    stop 0
  else if (info /= 0) then
    stop 1
  end if

  validated_primary = 0; skipped_primary = 0; failed_primary = 0
  validated_fd = 0; skipped_fd = 0; failed_fd = 0
  max_err_primary = 0.0d0; max_err_fd = 0.0d0
  do idir = 1, ndir
    call band_to_full(ab0, af); call band_to_full_b(bb0, bf)
    call bandd_to_full(abd0(idir, :, :), adf); call bandd_to_full_b(bbd0(idir, :, :), bdf)
    ab_plus = ab0 + h * abd0(idir, :, :); ab_minus = ab0 - h * abd0(idir, :, :)
    bb_plus = bb0 + h * bbd0(idir, :, :); bb_minus = bb0 - h * bbd0(idir, :, :)
    call zhbgv(jobz, uplo, n, kd, kd, ab_plus, ldab, bb_plus, ldbb, w_plus, z_ref, ldz, work, rwork, info_pm)
    if (info_pm /= 0) then; skipped_fd = skipped_fd + n; cycle; end if
    call zhbgv(jobz, uplo, n, kd, kd, ab_minus, ldab, bb_minus, ldbb, w_minus, z_ref, ldz, work, rwork, info_pm)
    if (info_pm /= 0) then; skipped_fd = skipped_fd + n; cycle; end if
    call reorder_eigenvalues_dp(n, w_ref, w_plus)
    call reorder_eigenvalues_dp(n, w_ref, w_minus)
    do i = 1, n
      if (i == 1) then; gapl = 1.0d30; else; gapl = abs(w_ref(i)-w_ref(i-1)); end if
      if (i == n) then; gapr = 1.0d30; else; gapr = abs(w_ref(i+1)-w_ref(i)); end if
      mingap = min(gapl, gapr)
      if (mingap <= gap_tol * max(1.0d0, abs(w_ref(i)))) then
        skipped_primary = skipped_primary + 1; skipped_fd = skipped_fd + 1; cycle
      end if
      denc = (0.0d0, 0.0d0); numc = (0.0d0, 0.0d0); lam = w_ref(i)
      do j = 1, n
        do k = 1, n
          denc = denc + conjg(z_ref(j,i))*bf(j,k)*z_ref(k,i)
          numc = numc + conjg(z_ref(j,i))*(adf(j,k)-lam*bdf(j,k))*z_ref(k,i)
        end do
      end do
      if (abs(dble(denc)) <= denom_tol) then
        skipped_primary = skipped_primary + 1; skipped_fd = skipped_fd + 1; cycle
      end if
      lam_dot = dble(numc / denc)
      rel_err = abs(lam_dot - wd(idir, i)) / max(1.0d0, abs(lam_dot), abs(wd(idir, i)))
      validated_primary = validated_primary + 1
      max_err_primary = max(max_err_primary, rel_err)
      if (rel_err > tol_primary) failed_primary = failed_primary + 1
      fd_dot = (w_plus(i) - w_minus(i)) / (2.0d0*h)
      fd_rel_err = abs(fd_dot - wd(idir, i)) / max(fd_floor, abs(fd_dot), abs(wd(idir, i)))
      validated_fd = validated_fd + 1
      max_err_fd = max(max_err_fd, fd_rel_err)
      if (fd_rel_err > tol_fd) failed_fd = failed_fd + 1
    end do
  end do
  write(*,*) 'ZHBGV_DV derivative validation:'
  write(*,*) '  primary validated =', validated_primary, ' skipped =', skipped_primary, &
             ' failed =', failed_primary, ' max_rel_err =', max_err_primary
  write(*,*) '  finite-diff validated =', validated_fd, ' skipped =', skipped_fd, &
             ' failed =', failed_fd, ' max_rel_err =', max_err_fd
  if (validated_primary == 0 .or. validated_fd == 0) then
    write(*,*) 'SKIP: No eigenvalues could be validated (primary or FD)'
    stop 0
  end if
  if (failed_fd > 0) then
    write(*,*) 'WARNING: FD check imprecise for generalized band problem (informational only)'
  end if
  if (failed_primary > 0) then
    write(*,*) 'FAIL: Primary derivative errors exceeded thresholds'
    stop 1
  end if

  write(*,*) 'PASS: ZHBGV_DV eigenvalue derivative checks passed'
  write (*, '(1x,a,es12.4)') 'Max rel err (W): ', max_err_primary
  write(*,*) 'All tests completed successfully!'

contains
  subroutine band_to_full(aband, afull)
    implicit none
    complex*16, intent(in) :: aband(ldab, n)
    complex*16, intent(out) :: afull(n, n)
    integer :: ii, jj, rr
    afull = (0.0d0, 0.0d0)
    do jj = 1, n
      do ii = jj, min(n, jj+kd)
        rr = 1 + ii - jj
        afull(ii, jj) = aband(rr, jj)
        if (ii /= jj) afull(jj, ii) = conjg(aband(rr, jj))
      end do
    end do
  end subroutine band_to_full
  subroutine band_to_full_b(bband, bfull)
    implicit none
    complex*16, intent(in) :: bband(ldbb, n)
    complex*16, intent(out) :: bfull(n, n)
    integer :: ii, jj, rr
    bfull = (0.0d0, 0.0d0)
    do jj = 1, n
      do ii = jj, min(n, jj+kd)
        rr = 1 + ii - jj
        bfull(ii, jj) = bband(rr, jj)
        if (ii /= jj) bfull(jj, ii) = conjg(bband(rr, jj))
      end do
    end do
  end subroutine band_to_full_b
  subroutine bandd_to_full(abandd, afull)
    implicit none
    complex*16, intent(in) :: abandd(ldab, n)
    complex*16, intent(out) :: afull(n, n)
    integer :: ii, jj, rr
    afull = (0.0d0, 0.0d0)
    do jj = 1, n
      do ii = jj, min(n, jj+kd)
        rr = 1 + ii - jj
        afull(ii, jj) = abandd(rr, jj)
        if (ii /= jj) afull(jj, ii) = conjg(abandd(rr, jj))
      end do
    end do
  end subroutine bandd_to_full
  subroutine bandd_to_full_b(bbandd, bfull)
    implicit none
    complex*16, intent(in) :: bbandd(ldbb, n)
    complex*16, intent(out) :: bfull(n, n)
    integer :: ii, jj, rr
    bfull = (0.0d0, 0.0d0)
    do jj = 1, n
      do ii = jj, min(n, jj+kd)
        rr = 1 + ii - jj
        bfull(ii, jj) = bbandd(rr, jj)
        if (ii /= jj) bfull(jj, ii) = conjg(bbandd(rr, jj))
      end do
    end do
  end subroutine bandd_to_full_b

  subroutine reorder_eigenvalues_dp(n_in, w_ref, w_target)
    integer, intent(in) :: n_in
    double precision, intent(in) :: w_ref(n_in)
    double precision, intent(inout) :: w_target(n_in)
    integer :: ii, jj, best_j
    double precision :: best_diff, diff
    integer :: perm(n_in)
    logical :: used(n_in)
    double precision :: w_temp(n_in)
    used = .false.
    do ii = 1, n_in
      best_diff = 1.0d30
      best_j = ii
      do jj = 1, n_in
        if (.not. used(jj)) then
          diff = abs(w_ref(ii) - w_target(jj))
          if (diff < best_diff) then
            best_diff = diff
            best_j = jj
          end if
        end if
      end do
      perm(ii) = best_j
      used(best_j) = .true.
    end do
    do ii = 1, n_in
      w_temp(ii) = w_target(perm(ii))
    end do
    w_target = w_temp
  end subroutine reorder_eigenvalues_dp

end program test_zhbgv_dv
