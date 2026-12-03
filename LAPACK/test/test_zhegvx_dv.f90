! Vector derivative validation for ZHEGVX_DV
program test_zhegvx_dv
  use test_precheck_common, only: make_well_separated_herm_zp
  implicit none
  external :: zhegvx, zhegvx_dv
  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
    end subroutine
  end interface
  integer, parameter :: n = 10, lda = n, ldb = n, ldz = n, ndir = 2
  double precision, parameter :: h = 1.0d-6, denom_tol = 1.0d-6, gap_tol = 5.0d-4
  double precision, parameter :: rel_tol = 1.0d-2, fd_floor = 1.0d-5
  integer :: itype
  character :: jobz, range, uplo
  integer :: info, m, lwork, lrwork, ifail(n)
  double precision :: vl, vu, abstol
  integer :: il, iu
  complex*16 :: a(lda, n), ad(ndir, lda, n), b(ldb, n), bd(ndir, ldb, n)
  complex*16 :: a0(lda, n), b0(ldb, n), ad0(ndir, lda, n), bd0(ndir, ldb, n)
  complex*16 :: aplus(lda, n), aminus(lda, n), bplus(ldb, n), bminus(ldb, n)
  double precision :: w(n), wd(ndir, n), wplus(n), wminus(n)
  complex*16 :: z(ldz, n), zd(ndir, ldz, n)
  complex*16, allocatable :: work(:), workd(:,:)
  double precision, allocatable :: rwork(:), rworkd(:,:)
  integer, allocatable :: iwork(:), iwork_fd(:)
  integer :: i, j, idir, k, mfd, iseed(4), validated, skipped, failed
  double precision :: r1(1), r2(1), lam, lam_dot, fd_dot, rel_err, fd_rel_err, gap, max_rel_err, max_fd_rel_err
  complex*16 :: numc, denc
  complex*16 :: zfd(ldz,n)
  integer :: ifail_fd(n)
  itype = 1
  jobz = 'V'
  range = 'A'
  uplo = 'L'
  vl = 0.0d0
  vu = 0.0d0
  il = 0
  iu = 0
  abstol = 0.0d0
  lwork = 2*n
  lrwork = 7*n
  allocate(work(lwork), workd(ndir, lwork), rwork(lrwork), rworkd(ndir, lrwork), iwork(5*n))
  iseed = (/623, 2236, 3440, 1505/)
  a = (0.0d0, 0.0d0)
  b = (0.0d0, 0.0d0)
  do i = 1, n
    a(i,i) = cmplx(real(i),  0.0d0, 8)
    b(i,i) = cmplx(real(n + 3 + i) + 20.0d0,  0.0d0, 8)
  end do
  do j = 1, n
    do i = j+1, n
      call dlarnv(1, iseed, 1, r1); call dlarnv(1, iseed, 1, r2)
      a(i,j) = cmplx((r1(1)*2-1)*0.05d0,  (r2(1)*2-1)*0.05d0, 8)
      call dlarnv(1, iseed, 1, r1); call dlarnv(1, iseed, 1, r2)
      b(i,j) = cmplx((r1(1)*2-1)*0.03d0,  (r2(1)*2-1)*0.03d0, 8)
      a(j,i) = conjg(a(i,j))
      b(j,i) = conjg(b(i,j))
    end do
  end do
  do idir = 1, ndir
    do j = 1, n
      do i = 1, n
        call dlarnv(1, iseed, 1, r1)
        call dlarnv(1, iseed, 1, r2)
        ad(idir, i, j) = cmplx(r1(1)*2-1,  r2(1)*2-1, 8)*0.001
        if (i == j) ad(idir, i, j) = cmplx(real(ad(idir, i, j)),  0.0d0, 8)
        call dlarnv(1, iseed, 1, r1); call dlarnv(1, iseed, 1, r2)
        bd(idir, i, j) = cmplx(r1(1)*2-1,  r2(1)*2-1, 8)*0.001
        if (i == j) bd(idir, i, j) = cmplx(real(bd(idir, i, j)),  0.0d0, 8)
      end do
    end do
    do i = 1, n
      do j = i+1, n
        ad(idir, i, j) = conjg(ad(idir, j, i))
        bd(idir, i, j) = conjg(bd(idir, j, i))
      end do
    end do
  end do
  allocate(iwork_fd(5*n))
  call make_well_separated_herm_zp(a, lda, n, uplo)
  a0 = a; b0 = b; ad0 = ad; bd0 = bd
  call zhegvx_dv(itype, jobz, range, uplo, n, a, ad, lda, b, bd, ldb, vl, vu, il, iu, &
    abstol, m, w, wd, z, zd, ldz, work, workd, lwork, rwork, rworkd, lrwork, iwork, ifail, info, ndir)
  if (info /= 0) then
    write(*,*) 'FAIL: ZHEGVX_DV info =', info
    stop 1
  end if
  validated = 0; skipped = 0; failed = 0
  max_rel_err = 0.0; max_fd_rel_err = 0.0
  do idir = 1, ndir
    aplus = a0 + h*ad0(idir, :, :); aminus = a0 - h*ad0(idir, :, :)
    bplus = b0 + h*bd0(idir, :, :); bminus = b0 - h*bd0(idir, :, :)
    call zhegvx(itype, jobz, range, uplo, n, aplus, lda, bplus, ldb, vl, vu, il, iu, &
      abstol, mfd, wplus, zfd, ldz, work, lwork, rwork, iwork_fd, ifail_fd, info)
    if (info /= 0) stop 1
    call zhegvx(itype, jobz, range, uplo, n, aminus, lda, bminus, ldb, vl, vu, il, iu, &
      abstol, mfd, wminus, zfd, ldz, work, lwork, rwork, iwork_fd, ifail_fd, info)
    if (info /= 0) stop 1
    do i = 1, m
      gap = huge(1.0)
      if (i > 1) gap = min(gap, abs(w(i)-w(i-1)))
      if (i < m) gap = min(gap, abs(w(i+1)-w(i)))
      if (gap <= gap_tol * max(1.0, abs(w(i)))) then
        skipped = skipped + 1
        cycle
      end if
      denc = (0.0, 0.0)
      do j = 1, n
        do k = 1, n
          denc = denc + conjg(z(j,i)) * b0(j,k) * z(k,i)
        end do
      end do
      if (abs(real(denc)) <= denom_tol) then
        skipped = skipped + 1
        cycle
      end if
      lam = w(i)
      numc = (0.0, 0.0)
      do j = 1, n
        do k = 1, n
          numc = numc + conjg(z(j,i)) * (ad0(idir, j, k) - lam*bd0(idir, j, k)) * z(k,i)
        end do
      end do
      lam_dot = real(numc / denc)
      rel_err = abs(lam_dot - wd(idir, i)) / max(1.0, abs(lam_dot), abs(wd(idir, i)))
      fd_dot = (wplus(i)-wminus(i)) / (2.0*h)
      fd_rel_err = abs(fd_dot - wd(idir, i)) / max(fd_floor, abs(fd_dot), abs(wd(idir, i)))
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
    write(*,*) 'SKIP: No eigenvalues could be validated'
    stop 0
  end if
  if (failed > 0) stop 1
  write(*,'(1x,a)') 'PASS: ZHEGVX_DV derivative validation passed'
  deallocate(work, workd, rwork, rworkd, iwork, iwork_fd)
end program test_zhegvx_dv
