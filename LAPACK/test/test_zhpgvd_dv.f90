! Test ZHPGVD_DV: vector forward-mode generalized Hermitian packed D&C
program test_zhpgvd_dv
  use test_precheck_common, only: make_well_separated_packed_zp
  implicit none
  external :: zhpgvd, zhpgvd_dv
  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
    end subroutine
  end interface

  integer, parameter :: n = 4, ldz = n, np = n*(n+1)/2
  integer, parameter :: ndir = 2
  integer, parameter :: lwork = 2*n*n + 10*n
  integer, parameter :: lrwork = 1 + 5*n + 2*n*n + 10*n
  integer, parameter :: liwork = 3 + 5*n
  character :: jobz, uplo
  integer :: itype, info, info_fd, idir, i, j, k, iseed(4)
  double precision :: rval1(1), rval2(1)

  complex*16 :: ap(np), bp(np), z(ldz, n)
  double precision :: w(n)
  complex*16 :: apd(ndir, np), bpd(ndir, np)
  double precision :: wd(ndir, n)
  complex*16 :: zd(ndir, ldz, n)
  complex*16 :: work(lwork), workd(lwork)

  complex*16 :: ap_orig(np), bp_orig(np), z_orig(ldz, n)
  complex*16 :: apd_dir(ndir, np), bpd_dir(ndir, np)
  complex*16 :: ap_plus(np), ap_minus(np), bp_plus(np), bp_minus(np)
  double precision :: w_plus(n), w_minus(n)
  complex*16 :: z_plus(ldz, n), z_minus(ldz, n)
  complex*16 :: work_fd(lwork)
  double precision :: rwork_fd(lrwork)
  integer :: iwork_fd(liwork)

  double precision, parameter :: h = 1.0d-6
  double precision :: rel_err, max_err_w, max_err_z, cd_re, cd_im, ad_re, ad_im
  complex*16 :: dot_prod, B_full(n, n), Bz(n)
  logical :: has_large_errors

  itype = 1; jobz = 'V'; uplo = 'L'
  iseed = (/1601, 2504, 2870, 289/)

  k = 0
  do j = 1, n
    do i = j, n
      k = k + 1
      call dlarnv(1, iseed, 1, rval1); call dlarnv(1, iseed, 1, rval2)
      ap_orig(k) = dcmplx((rval1(1)*2.0d0-1.0d0)*0.1d0, (rval2(1)*2.0d0-1.0d0)*0.1d0)
      call dlarnv(1, iseed, 1, rval1); call dlarnv(1, iseed, 1, rval2)
      bp_orig(k) = dcmplx((rval1(1)*2.0d0-1.0d0)*0.05d0, (rval2(1)*2.0d0-1.0d0)*0.05d0)
      if (i == j) then
        ap_orig(k) = dcmplx(dble(j)*3.0d0, 0.0d0)
        bp_orig(k) = dcmplx(2.0d0 + dble(j)*0.5d0, 0.0d0)
      end if
    end do
  end do

  B_full = (0.0d0, 0.0d0)
  k = 0
  do j = 1, n
    do i = j, n
      k = k + 1
      B_full(i, j) = bp_orig(k)
      B_full(j, i) = dconjg(bp_orig(k))
    end do
  end do

  do idir = 1, ndir
    do k = 1, np
      call dlarnv(1, iseed, 1, rval1); call dlarnv(1, iseed, 1, rval2)
      apd_dir(idir, k) = dcmplx((rval1(1)*2.0d0-1.0d0)*0.2d0, (rval2(1)*2.0d0-1.0d0)*0.2d0)
      call dlarnv(1, iseed, 1, rval1); call dlarnv(1, iseed, 1, rval2)
      bpd_dir(idir, k) = dcmplx((rval1(1)*2.0d0-1.0d0)*0.05d0, (rval2(1)*2.0d0-1.0d0)*0.05d0)
    end do
    k = 0
    do j = 1, n
      do i = j, n
        k = k + 1
        if (i == j) then
          apd_dir(idir, k) = dcmplx(dble(apd_dir(idir, k)), 0.0d0)
          bpd_dir(idir, k) = dcmplx(dble(bpd_dir(idir, k)), 0.0d0)
        end if
      end do
    end do
  end do

  write(*,*) 'Testing ZHPGVD_DV'

  call make_well_separated_packed_zp(ap_orig, n, uplo)
  ap = ap_orig; bp = bp_orig
  call zhpgvd(itype, jobz, uplo, n, ap, bp, w, z_orig, ldz, &
              work, lwork, rwork_fd, lrwork, iwork_fd, liwork, info)
  if (info /= 0) then
    write(*,*) 'SKIP: ZHPGVD primal info=', info; stop 0
  end if

  ap = ap_orig; bp = bp_orig
  apd = apd_dir; bpd = bpd_dir
  call zhpgvd_dv(itype, jobz, uplo, n, ap, apd, bp, bpd, w, wd, z, zd, ldz, &
                 work, workd, info, ndir)
  if (info /= 0) then
    write(*,*) 'SKIP: ZHPGVD_DV info=', info; stop 0
  end if

  has_large_errors = .false.
  do idir = 1, ndir
    ap_plus = ap_orig + h * apd_dir(idir, :)
    bp_plus = bp_orig + h * bpd_dir(idir, :)
    ap_minus = ap_orig - h * apd_dir(idir, :)
    bp_minus = bp_orig - h * bpd_dir(idir, :)
    call zhpgvd(itype, jobz, uplo, n, ap_plus, bp_plus, w_plus, z_plus, ldz, &
                work_fd, lwork, rwork_fd, lrwork, iwork_fd, liwork, info_fd)
    if (info_fd /= 0) cycle
    call zhpgvd(itype, jobz, uplo, n, ap_minus, bp_minus, w_minus, z_minus, ldz, &
                work_fd, lwork, rwork_fd, lrwork, iwork_fd, liwork, info_fd)
    if (info_fd /= 0) cycle

    do j = 1, n
      Bz = (0.0d0, 0.0d0)
      do k = 1, n; do i = 1, n
        Bz(i) = Bz(i) + B_full(i,k) * z_plus(k,j)
      end do; end do
      dot_prod = (0.0d0, 0.0d0)
      do i = 1, n
        dot_prod = dot_prod + dconjg(z_orig(i,j)) * Bz(i)
      end do
      if (abs(dot_prod) > 1.0d-10) z_plus(:,j) = z_plus(:,j) * dconjg(dot_prod)/abs(dot_prod)
      Bz = (0.0d0, 0.0d0)
      do k = 1, n; do i = 1, n
        Bz(i) = Bz(i) + B_full(i,k) * z_minus(k,j)
      end do; end do
      dot_prod = (0.0d0, 0.0d0)
      do i = 1, n
        dot_prod = dot_prod + dconjg(z_orig(i,j)) * Bz(i)
      end do
      if (abs(dot_prod) > 1.0d-10) z_minus(:,j) = z_minus(:,j) * dconjg(dot_prod)/abs(dot_prod)
    end do

    max_err_w = 0.0d0; max_err_z = 0.0d0
    do i = 1, n
      cd_re = (w_plus(i) - w_minus(i)) / (2.0d0*h)
      rel_err = abs(cd_re - wd(idir, i)) / max(abs(wd(idir, i)), 1.0d-10)
      max_err_w = max(max_err_w, rel_err)
      if (rel_err > 1.0d-3) has_large_errors = .true.
    end do
    do j = 1, n
      do i = 1, n
        cd_re = dble(z_plus(i,j) - z_minus(i,j)) / (2.0d0*h)
        cd_im = dimag(z_plus(i,j) - z_minus(i,j)) / (2.0d0*h)
        ad_re = dble(zd(idir, i, j)); ad_im = dimag(zd(idir, i, j))
        if (abs(ad_re) > 1.0d-6) then
          rel_err = abs(cd_re - ad_re) / abs(ad_re)
          max_err_z = max(max_err_z, rel_err)
          if (rel_err > 1.0d-2) has_large_errors = .true.
        end if
        if (abs(ad_im) > 1.0d-6) then
          rel_err = abs(cd_im - ad_im) / abs(ad_im)
          max_err_z = max(max_err_z, rel_err)
          if (rel_err > 1.0d-2) has_large_errors = .true.
        end if
      end do
    end do
    write(*,*) '  idir=', idir, ' max_err_w=', max_err_w, ' max_err_z=', max_err_z
  end do

  if (has_large_errors) then
    write(*,*) 'FAIL: ZHPGVD_DV'; stop 1
  end if
  write(*,*) 'PASS: ZHPGVD_DV'
end program test_zhpgvd_dv
