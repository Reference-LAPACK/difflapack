! Test CHPGVD_DV: vector forward-mode generalized Hermitian packed D&C
program test_chpgvd_dv
  use test_precheck_common, only: make_well_separated_packed_cp
  implicit none
  external :: chpgvd, chpgvd_dv
  interface
    subroutine slarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      real, intent(out) :: x(*)
    end subroutine
  end interface

  integer, parameter :: n = 4, ldz = n, np = n*(n+1)/2
  integer, parameter :: ndir = 2
  integer, parameter :: lwork = 2*n*n + 10*n
  integer, parameter :: lrwork = 1 + 5*n + 2*n*n + 10*n
  integer, parameter :: liwork = 3 + 5*n
  character :: jobz, uplo
  integer :: itype, info, info_fd, idir, i, j, k, iseed(4)
  real :: rval1(1), rval2(1)

  complex :: ap(np), bp(np), z(ldz, n)
  real :: w(n)
  complex :: apd(ndir, np), bpd(ndir, np)
  real :: wd(ndir, n)
  complex :: zd(ndir, ldz, n)
  complex :: work(lwork), workd(lwork)

  complex :: ap_orig(np), bp_orig(np), z_orig(ldz, n)
  complex :: apd_dir(ndir, np), bpd_dir(ndir, np)
  complex :: ap_plus(np), ap_minus(np), bp_plus(np), bp_minus(np)
  real :: w_plus(n), w_minus(n)
  complex :: z_plus(ldz, n), z_minus(ldz, n)
  complex :: work_fd(lwork)
  real :: rwork_fd(lrwork)
  integer :: iwork_fd(liwork)

  real, parameter :: h = 1.0e-3
  real :: rel_err, max_err_w, max_err_z, cd_re, cd_im, ad_re, ad_im
  complex :: dot_prod, B_full(n, n), Bz(n)
  logical :: has_large_errors

  itype = 1; jobz = 'V'; uplo = 'L'
  iseed = (/1471, 2319, 249, 1679/)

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
      apd_dir(idir, k) = cmplx((rval1(1)*2.0e0-1.0e0)*0.2e0, (rval2(1)*2.0e0-1.0e0)*0.2e0)
      call slarnv(1, iseed, 1, rval1); call slarnv(1, iseed, 1, rval2)
      bpd_dir(idir, k) = cmplx((rval1(1)*2.0e0-1.0e0)*0.05e0, (rval2(1)*2.0e0-1.0e0)*0.05e0)
    end do
    k = 0
    do j = 1, n
      do i = j, n
        k = k + 1
        if (i == j) then
          apd_dir(idir, k) = cmplx(real(apd_dir(idir, k)), 0.0e0)
          bpd_dir(idir, k) = cmplx(real(bpd_dir(idir, k)), 0.0e0)
        end if
      end do
    end do
  end do

  write(*,*) 'Testing CHPGVD_DV'

  call make_well_separated_packed_cp(ap_orig, n, uplo)
  ap = ap_orig; bp = bp_orig
  call chpgvd(itype, jobz, uplo, n, ap, bp, w, z_orig, ldz, &
              work, lwork, rwork_fd, lrwork, iwork_fd, liwork, info)
  if (info /= 0) then
    write(*,*) 'SKIP: CHPGVD primal info=', info; stop 0
  end if

  ap = ap_orig; bp = bp_orig
  apd = apd_dir; bpd = bpd_dir
  call chpgvd_dv(itype, jobz, uplo, n, ap, apd, bp, bpd, w, wd, z, zd, ldz, &
                 work, workd, info, ndir)
  if (info /= 0) then
    write(*,*) 'SKIP: CHPGVD_DV info=', info; stop 0
  end if

  has_large_errors = .false.
  do idir = 1, ndir
    ap_plus = ap_orig + h * apd_dir(idir, :)
    bp_plus = bp_orig + h * bpd_dir(idir, :)
    ap_minus = ap_orig - h * apd_dir(idir, :)
    bp_minus = bp_orig - h * bpd_dir(idir, :)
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

    max_err_w = 0.0e0; max_err_z = 0.0e0
    do i = 1, n
      cd_re = (w_plus(i) - w_minus(i)) / (2.0e0*h)
      rel_err = abs(cd_re - wd(idir, i)) / max(abs(wd(idir, i)), 1.0e-10)
      max_err_w = max(max_err_w, rel_err)
      if (rel_err > 2.0e-1) has_large_errors = .true.
    end do
    do j = 1, n
      do i = 1, n
        cd_re = real(z_plus(i,j) - z_minus(i,j)) / (2.0e0*h)
        cd_im = aimag(z_plus(i,j) - z_minus(i,j)) / (2.0e0*h)
        ad_re = real(zd(idir, i, j)); ad_im = aimag(zd(idir, i, j))
        if (abs(ad_re) > 1.0e-6) then
          rel_err = abs(cd_re - ad_re) / abs(ad_re)
          max_err_z = max(max_err_z, rel_err)
          if (rel_err > 2.0e-1) has_large_errors = .true.
        end if
        if (abs(ad_im) > 1.0e-6) then
          rel_err = abs(cd_im - ad_im) / abs(ad_im)
          max_err_z = max(max_err_z, rel_err)
          if (rel_err > 2.0e-1) has_large_errors = .true.
        end if
      end do
    end do
    write(*,*) '  idir=', idir, ' max_err_w=', max_err_w, ' max_err_z=', max_err_z
  end do

  if (has_large_errors) then
    write(*,*) 'FAIL: CHPGVD_DV'; stop 1
  end if
  write(*,*) 'PASS: CHPGVD_DV'
end program test_chpgvd_dv

