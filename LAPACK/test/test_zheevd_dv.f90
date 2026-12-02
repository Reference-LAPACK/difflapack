program test_zheevd_dv
  implicit none
  external :: zheevd, zheevd_dv
  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
    end subroutine
  end interface
  integer, parameter :: n = 6, lda = n, ndir = 2
  double precision, parameter :: h = 1.0d-6, tiny_denom = 1.0d-12
  double precision, parameter :: cluster_tol = 5.0d-4, tol_primary = 1.0d-2, tol_fd = 5.0d-1
  character :: jobz, uplo
  integer :: info, lwork, lrwork, liwork, idir, i, j, iseed(4)
  integer :: validated_primary, skipped_primary, failed_primary
  integer :: validated_fd, skipped_fd, failed_fd
  double precision :: max_err_primary, max_err_fd
  double precision :: r1(1), r2(1), denom, dlam_formula, dlam_fd, rel_err
  double precision :: gapl, gapr, mingap
  complex*16 :: a0(lda, n), a(lda, n), ad(ndir, lda, n), ad_orig(ndir, lda, n)
  complex*16 :: z_save(lda, n)
  complex*16 :: vec(n), y(n), q
  double precision :: w_ref(n), w(n), wd(ndir, n), w_plus(n), w_minus(n)
  complex*16, allocatable :: work(:), workd(:,:)
  double precision, allocatable :: rwork(:), rworkd(:,:)
  integer, allocatable :: iwork(:), iwork_fd(:)
  jobz = 'V'
  uplo = 'L'
  lwork = -1
  lrwork = -1
  liwork = -1
  allocate(work(1), rwork(1), iwork(1))
  call zheevd(jobz, uplo, n, a0, lda, w_ref, work, lwork, rwork, lrwork, iwork, liwork, info)
  lwork = max(1, int(dble(work(1))))
  lrwork = max(1, int(rwork(1)))
  liwork = max(1, iwork(1))
  deallocate(work, rwork, iwork)
  allocate(work(lwork), workd(ndir, lwork), rwork(lrwork), rworkd(ndir, lrwork), iwork(liwork), iwork_fd(liwork))
  iseed = (/3177, 1575, 1631, 3981/)

  a0 = (0.0d0, 0.0d0)
  do i = 1, n
    a0(i, i) = dcmplx(dble(i), 0.0d0)
  end do
  do i = 1, n
    do j = i + 1, n
      call dlarnv(1, iseed, 1, r1)
      call dlarnv(1, iseed, 1, r2)
      a0(j, i) = dcmplx((2.0d0*r1(1) - 1.0d0)*0.08d0, (2.0d0*r2(1) - 1.0d0)*0.08d0)
      a0(i, j) = dconjg(a0(j, i))
    end do
  end do

  do idir = 1, ndir
    do i = 1, n
      call dlarnv(1, iseed, 1, r1)
      ad(idir, i, i) = dcmplx((2.0d0*r1(1) - 1.0d0)*0.25d0, 0.0d0)
    end do
    do j = 1, n
      do i = j + 1, n
        call dlarnv(1, iseed, 1, r1)
        call dlarnv(1, iseed, 1, r2)
        ad(idir, i, j) = dcmplx((2.0d0*r1(1) - 1.0d0)*0.20d0, (2.0d0*r2(1) - 1.0d0)*0.20d0)
        ad(idir, j, i) = dconjg(ad(idir, i, j))
      end do
    end do
  end do

  a = a0
  call zheevd(jobz, uplo, n, a, lda, w_ref, work, lwork, rwork, lrwork, iwork, liwork, info)
  if (info /= 0) then
    write(*,*) 'FAIL: ZHEEVD reference info =', info
    stop 1
  end if

  ad_orig = ad
  a = a0
  call zheevd_dv(jobz, uplo, n, a, ad, lda, w, wd, work, workd, lwork, rwork, rworkd, lrwork, iwork, liwork, info, ndir)
  if (info /= 0) then
    write(*,*) 'FAIL: ZHEEVD_DV info =', info
    stop 1
  end if
  z_save = a

  validated_primary = 0
  skipped_primary = 0
  failed_primary = 0
  validated_fd = 0
  skipped_fd = 0
  failed_fd = 0
  max_err_primary = 0.0d0
  max_err_fd = 0.0d0

  do idir = 1, ndir
    do i = 1, n
      if (i == 1) then
        gapl = 1.0d30
      else
        gapl = abs(w_ref(i) - w_ref(i-1))
      end if
      if (i == n) then
        gapr = 1.0d30
      else
        gapr = abs(w_ref(i+1) - w_ref(i))
      end if
      mingap = min(gapl, gapr)

      vec = z_save(:, i)
      denom = dble(dot_product(vec, vec))
      if (denom <= tiny_denom) then
        skipped_primary = skipped_primary + 1
        skipped_fd = skipped_fd + 1
        cycle
      end if
      if (mingap <= cluster_tol * (1.0d0 + abs(w_ref(i)))) then
        skipped_primary = skipped_primary + 1
        skipped_fd = skipped_fd + 1
        cycle
      end if

      y = matmul(ad_orig(idir, :, :), vec)
      q = dot_product(vec, y)
      dlam_formula = dble(q) / denom
      rel_err = abs(dlam_formula - wd(idir, i)) / max(1.0d0, abs(dlam_formula), abs(wd(idir, i)))
      validated_primary = validated_primary + 1
      max_err_primary = max(max_err_primary, rel_err)
      if (rel_err > tol_primary) failed_primary = failed_primary + 1

      a = a0 + h * ad_orig(idir, :, :)
      call zheevd(jobz, uplo, n, a, lda, w_plus, work, lwork, rwork, lrwork, iwork_fd, liwork, info)
      if (info /= 0) then
        write(*,*) 'FAIL: ZHEEVD +h info =', info
        stop 1
      end if
      a = a0 - h * ad_orig(idir, :, :)
      call zheevd(jobz, uplo, n, a, lda, w_minus, work, lwork, rwork, lrwork, iwork_fd, liwork, info)
      if (info /= 0) then
        write(*,*) 'FAIL: ZHEEVD -h info =', info
        stop 1
      end if

      dlam_fd = (w_plus(i) - w_minus(i)) / (2.0d0 * h)
      rel_err = abs(dlam_fd - wd(idir, i)) / max(1.0d0, abs(dlam_fd), abs(wd(idir, i)))
      validated_fd = validated_fd + 1
      max_err_fd = max(max_err_fd, rel_err)
      if (rel_err > tol_fd) failed_fd = failed_fd + 1
    end do
  end do

  write(*,*) 'ZHEEVD_DV derivative validation:'
  write(*,*) '  primary validated =', validated_primary, ' skipped =', skipped_primary, &
             ' max_rel_err =', max_err_primary
  write(*,*) '  finite-diff validated =', validated_fd, ' skipped =', skipped_fd, &
             ' max_rel_err =', max_err_fd

  if (validated_primary + validated_fd == 0) then
    write(*,*) 'SKIP: No eigenvalues could be validated'
    stop 0
  end if
  if (failed_primary > 0 .or. failed_fd > 0) then
    write(*,*) 'FAIL: Derivative errors exceeded thresholds'
    stop 1
  end if

  write(*,*) 'PASS: ZHEEVD_DV derivative checks passed'
  deallocate(work, workd, rwork, rworkd, iwork, iwork_fd)
end program test_zheevd_dv
