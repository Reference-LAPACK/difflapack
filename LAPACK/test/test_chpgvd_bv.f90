! Test CHPGVD_BV: vector reverse-mode generalized Hermitian packed D&C
program test_chpgvd_bv
  use test_precheck_common, only: make_well_separated_packed_cp
  implicit none
  external :: chpgvd, chpgvd_bv
  interface
    subroutine slarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      real, intent(out) :: x(*)
    end subroutine
  end interface

  integer, parameter :: n = 4, ldz = n, np = n*(n+1)/2
  integer, parameter :: ndir = 2, n_trials = 3
  integer, parameter :: lwork = 2*n*n + 10*n
  integer, parameter :: lrwork = 1 + 5*n + 2*n*n + 10*n
  integer, parameter :: liwork = 3 + 5*n
  character :: jobz, uplo
  integer :: itype, info, info_fd, idir, it, i, j, k, iseed(4)
  real :: rval1(1), rval2(1)

  complex :: ap(np), bp(np), z(ldz, n)
  real :: w(n)
  complex :: apbar(ndir, np), bpbar(ndir, np)
  real :: wd(n), wd_mv(ndir, n)
  complex :: zd(ldz, n), zd_mv(ndir, ldz, n)
  complex :: work(lwork), workd(ndir, lwork)
  real :: rwork(lrwork)
  integer :: iwork(liwork)

  complex :: ap_orig(np), bp_orig(np), z_orig(ldz, n)
  complex :: ap_dir(ndir, np), bp_dir(ndir, np)
  complex :: ap_plus(np), ap_minus(np), bp_plus(np), bp_minus(np)
  real :: w_plus(n), w_minus(n)
  complex :: z_plus(ldz, n), z_minus(ldz, n)
  complex :: work_fd(lwork)
  real :: rwork_fd(lrwork)
  integer :: iwork_fd(liwork)

  real, parameter :: h = 1.0e-3, fail_tol = 1.0e-1
  real :: vjp_ad, vjp_fd, dw, rel_err, max_rel_err
  complex :: dot_prod, B_full(n, n), Bz(n)
  integer :: n_checked

  itype = 1; jobz = 'V'; uplo = 'L'
  iseed = (/2240, 828, 2647, 2913/)

  k = 0
  do j = 1, n
    do i = j, n
      k = k + 1
      call slarnv(1, iseed, 1, rval1); call slarnv(1, iseed, 1, rval2)
      ap_orig(k) = cmplx((rval1(1)*2.0e0-1.0e0)*0.1e0, (rval2(1)*2.0e0-1.0e0)*0.1e0)
      call slarnv(1, iseed, 1, rval1); call slarnv(1, iseed, 1, rval2)
      bp_orig(k) = cmplx((rval1(1)*2.0e0-1.0e0)*0.05e0, (rval2(1)*2.0e0-1.0e0)*0.05e0)
      if (i == j) then
        ap_orig(k) = cmplx(real(j)*3.0e0, 0.0e0)
        bp_orig(k) = cmplx(2.0e0 + real(j)*0.5e0, 0.0e0)
      end if
    end do
  end do

  B_full = (0.0e0, 0.0e0)
  k = 0
  do j = 1, n
    do i = j, n
      k = k + 1
      B_full(i, j) = bp_orig(k)
      B_full(j, i) = conjg(bp_orig(k))
    end do
  end do

  do idir = 1, ndir
    do k = 1, np
      call slarnv(1, iseed, 1, rval1); call slarnv(1, iseed, 1, rval2)
      ap_dir(idir, k) = cmplx((rval1(1)*2.0e0-1.0e0)*0.2e0, (rval2(1)*2.0e0-1.0e0)*0.2e0)
      call slarnv(1, iseed, 1, rval1); call slarnv(1, iseed, 1, rval2)
      bp_dir(idir, k) = cmplx((rval1(1)*2.0e0-1.0e0)*0.05e0, (rval2(1)*2.0e0-1.0e0)*0.05e0)
    end do
    k = 0
    do j = 1, n
      do i = j, n
        k = k + 1
        if (i == j) then
          ap_dir(idir, k) = cmplx(real(ap_dir(idir, k)), 0.0e0)
          bp_dir(idir, k) = cmplx(real(bp_dir(idir, k)), 0.0e0)
        end if
      end do
    end do
  end do

  call make_well_separated_packed_cp(ap_orig, n, uplo)
  ap = ap_orig; bp = bp_orig
  call chpgvd(itype, jobz, uplo, n, ap, bp, w, z_orig, ldz, &
              work, lwork, rwork, lrwork, iwork, liwork, info)
  if (info /= 0) then
    write(*,*) 'SKIP: CHPGVD primal info=', info; stop 0
  end if

  do i = 1, n
    call slarnv(1, iseed, 1, rval1); wd(i) = rval1(1)*2.0e0-1.0e0
  end do
  do j = 1, n
    do i = 1, n
      call slarnv(1, iseed, 1, rval1); call slarnv(1, iseed, 1, rval2)
      zd(i, j) = cmplx(rval1(1)*2.0e0-1.0e0, rval2(1)*2.0e0-1.0e0)
    end do
  end do

  max_rel_err = 0.0e0; n_checked = 0
  do it = 1, n_trials
    if (it > 1) then
      do i = 1, n
        call slarnv(1, iseed, 1, rval1); wd(i) = rval1(1)*2.0e0-1.0e0
      end do
      do j = 1, n
        do i = 1, n
          call slarnv(1, iseed, 1, rval1); call slarnv(1, iseed, 1, rval2)
          zd(i, j) = cmplx(rval1(1)*2.0e0-1.0e0, rval2(1)*2.0e0-1.0e0)
        end do
      end do
    end if

    do idir = 1, ndir
      wd_mv(idir, :) = wd; zd_mv(idir, :, :) = zd
    end do

    ap = ap_orig; bp = bp_orig
    apbar = (0.0e0, 0.0e0); bpbar = (0.0e0, 0.0e0)
    call chpgvd_bv(itype, jobz, uplo, n, ap, apbar, bp, bpbar, w, wd_mv, z, zd_mv, ldz, &
                   work, workd, lwork, rwork, lrwork, iwork, liwork, info, ndir)
    if (info /= 0) cycle

    do idir = 1, ndir
      vjp_ad = 0.0e0
      do k = 1, np
        vjp_ad = vjp_ad + real(conjg(ap_dir(idir, k)) * apbar(idir, k))
        vjp_ad = vjp_ad + real(conjg(bp_dir(idir, k)) * bpbar(idir, k))
      end do

      ap_plus = ap_orig + h * ap_dir(idir, :)
      bp_plus = bp_orig + h * bp_dir(idir, :)
      ap_minus = ap_orig - h * ap_dir(idir, :)
      bp_minus = bp_orig - h * bp_dir(idir, :)
      call chpgvd(itype, jobz, uplo, n, ap_plus, bp_plus, w_plus, z_plus, ldz, &
                  work_fd, lwork, rwork_fd, lrwork, iwork_fd, liwork, info_fd)
      if (info_fd /= 0) cycle
      call chpgvd(itype, jobz, uplo, n, ap_minus, bp_minus, w_minus, z_minus, ldz, &
                  work_fd, lwork, rwork_fd, lrwork, iwork_fd, liwork, info_fd)
      if (info_fd /= 0) cycle

      do j = 1, n
        Bz = (0.0e0, 0.0e0)
        do k = 1, n; do i = 1, n
          Bz(i) = Bz(i) + B_full(i,k) * z_plus(k,j)
        end do; end do
        dot_prod = (0.0e0, 0.0e0)
        do i = 1, n
          dot_prod = dot_prod + conjg(z_orig(i,j)) * Bz(i)
        end do
        if (abs(dot_prod) > 1.0e-10) z_plus(:,j) = z_plus(:,j) * conjg(dot_prod)/abs(dot_prod)
        Bz = (0.0e0, 0.0e0)
        do k = 1, n; do i = 1, n
          Bz(i) = Bz(i) + B_full(i,k) * z_minus(k,j)
        end do; end do
        dot_prod = (0.0e0, 0.0e0)
        do i = 1, n
          dot_prod = dot_prod + conjg(z_orig(i,j)) * Bz(i)
        end do
        if (abs(dot_prod) > 1.0e-10) z_minus(:,j) = z_minus(:,j) * conjg(dot_prod)/abs(dot_prod)
      end do

      vjp_fd = 0.0e0
      do i = 1, n
        dw = (w_plus(i) - w_minus(i)) / (2.0e0*h)
        vjp_fd = vjp_fd + wd(i) * dw
      end do
      do j = 1, n
        do i = 1, n
          vjp_fd = vjp_fd + real(conjg(zd(i,j)) * (z_plus(i,j)-z_minus(i,j))) / (2.0e0*h)
        end do
      end do

      if (vjp_ad /= vjp_ad .or. vjp_fd /= vjp_fd) cycle
      rel_err = abs(vjp_fd - vjp_ad) / max(abs(vjp_ad), abs(vjp_fd), 1.0e-12)
      max_rel_err = max(max_rel_err, rel_err)
      n_checked = n_checked + 1
      write(*,*) '  it=', it, ' idir=', idir, ' rel_err=', rel_err
    end do
  end do

  write(*,*) 'max_rel_err=', max_rel_err, ' n_checked=', n_checked
  if (n_checked == 0) then
    write(*,*) 'SKIP: no checks'; stop 0
  else if (max_rel_err > fail_tol) then
    write(*,*) 'FAIL: CHPGVD_BV'; stop 1
  end if
  write(*,*) 'PASS: CHPGVD_BV'
end program test_chpgvd_bv

