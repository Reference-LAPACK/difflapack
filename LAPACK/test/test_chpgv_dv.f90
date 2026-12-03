! Vector derivative validation for CHPGV_DV
program test_chpgv_dv
  use test_precheck_common, only: make_well_separated_packed_cp
  implicit none
  external :: chpgv, chpgv_dv
  interface
    subroutine slarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      real, intent(out) :: x(*)
    end subroutine
  end interface
  integer, parameter :: n = 4, ldz = n, ndir = 2
  integer, parameter :: npack = n*(n+1)/2
  real, parameter :: h = 1.0e-3, denom_tol = 1.0e-6, gap_tol = 5.0e-4
  real, parameter :: rel_tol = 1.0e-2, fd_floor = 1.0e-5
  integer :: itype
  character :: jobz, uplo
  integer :: info, i, j, k, idir, idx, validated, skipped, failed
  complex :: ap(npack), apd(ndir, npack), bp(npack), bpd(ndir, npack)
  complex :: ap0(npack), apd0(ndir, npack), bp0(npack), bpd0(ndir, npack)
  complex :: ap_plus(npack), ap_minus(npack), bp_plus(npack), bp_minus(npack)
  real :: w(n), wd(ndir, n)
  complex :: z(ldz, n), zd(ndir, ldz, n)
  real :: wplus(n), wminus(n)
  complex :: work(2*n), workd(ndir, 2*n)
  real :: rwork(3*n-2)
  complex :: af(n,n), bf(n,n), adf(n,n), bdf(n,n), numc, denc
  integer :: iseed(4)
  real :: r1(1), r2(1), lam, lam_dot, fd_dot, rel_err, fd_rel_err, gap, max_rel_err, max_fd_rel_err
  itype = 1
  jobz = 'V'
  uplo = 'L'
  iseed = (/3288, 2582, 2238, 871/)
  k = 0
  do j = 1, n
    do i = j, n
      k = k + 1
      call slarnv(1, iseed, 1, r1)
      call slarnv(1, iseed, 1, r2)
      ap(k) = cmplx(r1(1)*2-1, r2(1)*2-1)*0.5
      if (i == j) ap(k) = cmplx(real(ap(k)), 0.0e0)
      call slarnv(1, iseed, 1, r1); call slarnv(1, iseed, 1, r2)
      bp(k) = cmplx(r1(1)*2-1, r2(1)*2-1)*0.2
      if (i == j) bp(k) = bp(k) + (1.5e0, 0.0e0)
    end do
  end do
  call make_well_separated_packed_cp(ap, n, uplo)
  do idir = 1, ndir
    k = 0
    do j = 1, n
      do i = j, n
        k = k + 1
        call slarnv(1, iseed, 1, r1)
        call slarnv(1, iseed, 1, r2)
        apd(idir, k) = cmplx(r1(1)*2-1, r2(1)*2-1)*0.001
        if (i == j) apd(idir, k) = cmplx(real(apd(idir, k)), 0.0e0)
        call slarnv(1, iseed, 1, r1); call slarnv(1, iseed, 1, r2)
        bpd(idir, k) = cmplx(r1(1)*2-1, r2(1)*2-1)*0.001
        if (i == j) bpd(idir, k) = cmplx(real(bpd(idir, k)), 0.0e0)
      end do
    end do
  end do
  ap0 = ap; bp0 = bp; apd0 = apd; bpd0 = bpd
  call chpgv_dv(itype, jobz, uplo, n, ap, apd, bp, bpd, w, wd, z, zd, ldz, work, workd, info, ndir)
  if (info == -300 .or. info == -301 .or. info == -302) then
    write(*,*) 'SKIP: Numerical condition not met (INFO=', info, ')'
    stop 0
  else if (info /= 0) then
    write(*,*) 'FAIL: CHPGV_DV info =', info
    stop 1
  end if
  validated = 0; skipped = 0; failed = 0
  max_rel_err = 0.0; max_fd_rel_err = 0.0
  do idir = 1, ndir
    ap_plus = ap0 + h*apd0(idir, :); ap_minus = ap0 - h*apd0(idir, :)
    bp_plus = bp0 + h*bpd0(idir, :); bp_minus = bp0 - h*bpd0(idir, :)
    call chpgv(itype, jobz, uplo, n, ap_plus, bp_plus, wplus, z, ldz, work, rwork, info)
    if (info /= 0) stop 1
    call chpgv(itype, jobz, uplo, n, ap_minus, bp_minus, wminus, z, ldz, work, rwork, info)
    if (info /= 0) stop 1
    call reorder_eigenvalues_sp(n, w, wplus)
    call reorder_eigenvalues_sp(n, w, wminus)
    af = (0.0,0.0); bf = (0.0,0.0); adf = (0.0,0.0); bdf = (0.0,0.0)
    idx = 0
    do j = 1, n
      do i = j, n
        idx = idx + 1
        af(i,j) = ap0(idx); bf(i,j) = bp0(idx)
        adf(i,j) = apd0(idir, idx); bdf(i,j) = bpd0(idir, idx)
        if (i /= j) then
          af(j,i) = conjg(af(i,j)); bf(j,i) = conjg(bf(i,j))
          adf(j,i) = conjg(adf(i,j)); bdf(j,i) = conjg(bdf(i,j))
        end if
      end do
    end do
    do i = 1, n
      gap = huge(1.0)
      if (i > 1) gap = min(gap, abs(w(i)-w(i-1)))
      if (i < n) gap = min(gap, abs(w(i+1)-w(i)))
      if (gap <= gap_tol * max(1.0, abs(w(i)))) then
        skipped = skipped + 1
        cycle
      end if
      denc = (0.0,0.0); numc = (0.0,0.0); lam = w(i)
      do j = 1, n
        do k = 1, n
          denc = denc + conjg(z(j,i))*bf(j,k)*z(k,i)
          numc = numc + conjg(z(j,i))*(adf(j,k)-lam*bdf(j,k))*z(k,i)
        end do
      end do
      if (abs(real(denc)) <= denom_tol) then
        skipped = skipped + 1
        cycle
      end if
      lam_dot = real(numc/denc)
      rel_err = abs(lam_dot - wd(idir, i))/max(1.0,abs(lam_dot),abs(wd(idir, i)))
      fd_dot = (wplus(i)-wminus(i))/(2.0*h)
      fd_rel_err = abs(fd_dot-wd(idir, i))/max(fd_floor,abs(fd_dot),abs(wd(idir, i)))
      max_rel_err = max(max_rel_err, rel_err)
      max_fd_rel_err = max(max_fd_rel_err, fd_rel_err)
      validated = validated + 1
      if (rel_err > rel_tol) failed = failed + 1
    end do
  end do
  write(*,'(1x,a,i0,2x,a,i0)') 'validated =', validated, 'skipped =', skipped
  write(*,'(1x,a,1pe12.4)') 'max relative error (Rayleigh) =', max_rel_err
  write(*,'(1x,a,1pe12.4)') 'max relative error (finite diff diagnostic) =', max_fd_rel_err
  if (validated == 0) then
    write(*,'(1x,a)') 'SKIP: No eigenvalues could be validated'
    stop 0
  end if
  if (failed > 0) then
    write(*,'(1x,a)') 'FAIL: Derivative errors exceeded thresholds'
    stop 1
  end if
  write(*,'(1x,a)') 'PASS: CHPGV_DV derivative validation passed'

contains

  subroutine reorder_eigenvalues_sp(n_in, w_ref, w_target)
    integer, intent(in) :: n_in
    real, intent(in) :: w_ref(n_in)
    real, intent(inout) :: w_target(n_in)
    integer :: ii, jj, best_j
    real :: best_diff, diff
    integer :: perm(n_in)
    logical :: used(n_in)
    real :: w_temp(n_in)
    used = .false.
    do ii = 1, n_in
      best_diff = 1.0e30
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
  end subroutine reorder_eigenvalues_sp

end program test_chpgv_dv
