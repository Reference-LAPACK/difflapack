! Vector derivative validation for ZHPGVX_DV
program test_zhpgvx_dv
  use test_precheck_common, only: make_well_separated_packed_zp
  implicit none
  external :: zhpgvx, zhpgvx_dv
  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
    end subroutine
  end interface
  integer, parameter :: n = 4, ldz = n, ndir = 2
  integer, parameter :: npack = n*(n+1)/2
  integer, parameter :: lwork = 2*n, lrwork = 7*n
  double precision, parameter :: h = 2.5d-6, denom_tol = 1.0d-12, gap_tol = 5.0d-8
  double precision, parameter :: rel_tol = 5.0d-3, fd_floor = 1.0d-12
  integer :: itype, m
  character :: jobz, range, uplo
  double precision :: vl, vu, abstol
  integer :: il, iu, info
  integer :: ifail(n)
  complex*16 :: ap(npack), apd(ndir, npack), bp(npack), bpd(ndir, npack)
  double precision :: w(n), wd(ndir, n), wplus(n), wminus(n)
  complex*16 :: z(ldz, n), zd(ndir, ldz, n)
  complex*16 :: work(lwork), workd(ndir, lwork)
  double precision :: rwork(lrwork), rworkd(ndir, lrwork)
  integer :: iwork(5*n)
  integer :: i, j, idir, k, idx, mfd, iseed(4), validated, skipped, failed
  double precision :: r1(1), r2(1), lam, lam_dot, fd_dot, rel_err, fd_rel_err, gap, max_rel_err, max_fd_rel_err
  complex*16 :: ap0(npack), apd0(ndir, npack), bp0(npack), bpd0(ndir, npack)
  complex*16 :: ap_plus(npack), ap_minus(npack), bp_plus(npack), bp_minus(npack)
  complex*16 :: af(n,n), bf(n,n), adf(n,n), bdf(n,n), numc, denc, zfd(ldz,n)
  integer :: ifail_fd(n)
  itype = 1
  jobz = 'V'
  uplo = 'L'
  range = 'A'
  vl = 0.0d0
  vu = 0.0d0
  il = 0
  iu = 0
  abstol = 0.0d0
  iseed = (/1379, 849, 2395, 4093/)
  k = 0
  do j = 1, n
    do i = j, n
      k = k + 1
      call dlarnv(1, iseed, 1, r1)
      call dlarnv(1, iseed, 1, r2)
      ap(k) = dcmplx(r1(1)*2.0d0-1.0d0, r2(1)*2.0d0-1.0d0)*0.5d0
      if (i == j) ap(k) = dcmplx(dble(ap(k)), 0.0d0)
      call dlarnv(1, iseed, 1, r1); call dlarnv(1, iseed, 1, r2)
      bp(k) = dcmplx(r1(1)*2.0d0-1.0d0, r2(1)*2.0d0-1.0d0)*0.2d0
      if (i == j) bp(k) = bp(k) + (1.5d0, 0.0d0)
    end do
  end do
  call make_well_separated_packed_zp(ap, n, uplo)
  do idir = 1, ndir
    k = 0
    do j = 1, n
      do i = j, n
        k = k + 1
        call dlarnv(1, iseed, 1, r1)
        call dlarnv(1, iseed, 1, r2)
        apd(idir, k) = dcmplx(r1(1)*2.0d0-1.0d0, r2(1)*2.0d0-1.0d0)*0.001d0
        if (i == j) apd(idir, k) = dcmplx(dble(apd(idir, k)), 0.0d0)
        call dlarnv(1, iseed, 1, r1); call dlarnv(1, iseed, 1, r2)
        bpd(idir, k) = dcmplx(r1(1)*2.0d0-1.0d0, r2(1)*2.0d0-1.0d0)*0.001d0
        if (i == j) bpd(idir, k) = dcmplx(dble(bpd(idir, k)), 0.0d0)
      end do
    end do
  end do
  ap0 = ap; bp0 = bp; apd0 = apd; bpd0 = bpd
  call zhpgvx_dv(itype, jobz, range, uplo, n, ap, apd, bp, bpd, vl, vu, il, iu, abstol, m, w, wd, z, zd, ldz, &
    work, workd, lwork, rwork, rworkd, lrwork, iwork, ifail, info, ndir)
  if (info /= 0) then
    write(*,*) 'FAIL: ZHPGVX_DV info =', info
    stop 1
  end if
  validated = 0; skipped = 0; failed = 0
  max_rel_err = 0.0d0; max_fd_rel_err = 0.0d0
  do idir = 1, ndir
    ap_plus = ap0 + h*apd0(idir, :); ap_minus = ap0 - h*apd0(idir, :)
    bp_plus = bp0 + h*bpd0(idir, :); bp_minus = bp0 - h*bpd0(idir, :)
    call zhpgvx(itype, jobz, range, uplo, n, ap_plus, bp_plus, vl, vu, il, iu, abstol, mfd, &
      wplus, zfd, ldz, work, rwork, iwork, ifail_fd, info)
    if (info /= 0) stop 1
    call zhpgvx(itype, jobz, range, uplo, n, ap_minus, bp_minus, vl, vu, il, iu, abstol, mfd, &
      wminus, zfd, ldz, work, rwork, iwork, ifail_fd, info)
    if (info /= 0) stop 1
    af=(0.0d0,0.0d0); bf=(0.0d0,0.0d0); adf=(0.0d0,0.0d0); bdf=(0.0d0,0.0d0); idx=0
    do j=1,n; do i=j,n
      idx=idx+1
      af(i,j)=ap0(idx); bf(i,j)=bp0(idx); adf(i,j)=apd0(idir, idx); bdf(i,j)=bpd0(idir, idx)
      if(i/=j) then
        af(j,i)=dconjg(af(i,j)); bf(j,i)=dconjg(bf(i,j)); adf(j,i)=dconjg(adf(i,j)); bdf(j,i)=dconjg(bdf(i,j))
      end if
    end do; end do
    do i=1,m
      gap=huge(1.0d0); if(i>1) gap=min(gap,abs(w(i)-w(i-1))); if(i<m) gap=min(gap,abs(w(i+1)-w(i)))
      if(gap <= gap_tol*max(1.0d0,abs(w(i)))) then; skipped=skipped+1; cycle; end if
      denc=(0.0d0,0.0d0); numc=(0.0d0,0.0d0); lam=w(i)
      do j=1,n; do k=1,n
        denc=denc+dconjg(z(j,i))*bf(j,k)*z(k,i)
        numc=numc+dconjg(z(j,i))*(adf(j,k)-lam*bdf(j,k))*z(k,i)
      end do; end do
      if(abs(dble(denc)) <= denom_tol) then; skipped=skipped+1; cycle; end if
      lam_dot=dble(numc/denc)
      rel_err=abs(lam_dot-wd(idir, i))/max(1.0d0,abs(lam_dot),abs(wd(idir, i)))
      fd_dot=(wplus(i)-wminus(i))/(2.0d0*h)
      fd_rel_err=abs(fd_dot-wd(idir, i))/max(fd_floor,abs(fd_dot),abs(wd(idir, i)))
      max_rel_err=max(max_rel_err,rel_err); max_fd_rel_err=max(max_fd_rel_err,fd_rel_err)
      validated=validated+1; if(rel_err>rel_tol) failed=failed+1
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
  write(*,'(1x,a)') 'PASS: ZHPGVX_DV derivative validation passed'
end program test_zhpgvx_dv
