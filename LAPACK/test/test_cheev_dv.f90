program test_cheev_dv
  implicit none
  external :: cheev, cheev_dv
  interface
    subroutine slarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      real, intent(out) :: x(*)
    end subroutine
  end interface
  integer, parameter :: n = 6, lda = n, ndir = 2
  real, parameter :: h = 1.0e-1, tiny_denom = 1.0e-7
  real, parameter :: cluster_tol = 5.0e-4, tol_primary = 5.0e-2, tol_fd = 5.0e-1
  character :: jobz, uplo
  character :: uplo_values(2)
  integer :: uplo_idx
  integer :: info, lwork, idir, i, j, iseed(4)
  integer :: validated_primary, skipped_primary, failed_primary
  integer :: validated_fd, skipped_fd, failed_fd
  real :: max_err_primary, max_err_fd
  real :: r1(1), r2(1), denom, dlam_formula, dlam_fd, rel_err
  real :: gapl, gapr, mingap
  complex :: a0(lda, n), a(lda, n), ad(ndir, lda, n), ad_orig(ndir, lda, n), vec(n), y(n)
  real :: w_ref(n), w(n), wd(ndir, n), w_plus(n), w_minus(n)
  real :: rwork(3*n-2), rworkd(ndir, 3*n-2), rwork_fd(3*n-2)
  complex, allocatable :: work(:), workd(:,:), work_fd(:)
  complex :: q

  jobz = 'V'
  uplo_values(1) = 'L'
  uplo_values(2) = 'U'
  uplo = 'L'
  lwork = max(1, 2*n - 1)
  allocate(work(lwork), workd(ndir, lwork), work_fd(lwork))

  iseed = (/4058, 78, 2838, 1677/)

  a0 = (0.0e0, 0.0e0)
  do i = 1, n
    a0(i, i) = cmplx(real(i), 0.0e0)
  end do
  do j = 1, n
    do i = j + 1, n
      call slarnv(1, iseed, 1, r1)
      call slarnv(1, iseed, 1, r2)
      a0(i, j) = cmplx((2.0e0*r1(1) - 1.0e0)*0.08e0, (2.0e0*r2(1) - 1.0e0)*0.08e0)
      a0(j, i) = conjg(a0(i, j))
    end do
  end do

  do idir = 1, ndir
    do i = 1, n
      call slarnv(1, iseed, 1, r1)
      ad(idir, i, i) = cmplx((2.0e0*r1(1) - 1.0e0)*0.25e0, 0.0e0)
    end do
    do j = 1, n
      do i = j + 1, n
        call slarnv(1, iseed, 1, r1)
        call slarnv(1, iseed, 1, r2)
        ad(idir, i, j) = cmplx((2.0e0*r1(1) - 1.0e0)*0.20e0, (2.0e0*r2(1) - 1.0e0)*0.20e0)
        ad(idir, j, i) = conjg(ad(idir, i, j))
      end do
    end do
  end do

  ad_orig = ad

  do uplo_idx = 1, 2
    uplo = uplo_values(uplo_idx)
    write(*,*) 'Case: UPLO=', uplo

    a = a0
    call cheev(jobz, uplo, n, a, lda, w_ref, work, lwork, rwork, info)
    if (info /= 0) then
      write(*,*) 'FAIL: CHEEV reference info =', info
      stop 1
    end if

    a = a0
    ad = ad_orig
    call cheev_dv(jobz, uplo, n, a, ad, lda, w, wd, work, workd, lwork, rwork, rworkd, info, ndir)
    if (info /= 0) then
      write(*,*) 'FAIL: CHEEV_DV info =', info
      stop 1
    end if

    validated_primary = 0
    skipped_primary = 0
    failed_primary = 0
    validated_fd = 0
    skipped_fd = 0
    failed_fd = 0
    max_err_primary = 0.0e0
    max_err_fd = 0.0e0

    do idir = 1, ndir
      do i = 1, n
      if (i == 1) then
        gapl = 1.0e30
      else
        gapl = abs(w_ref(i) - w_ref(i-1))
      end if
      if (i == n) then
        gapr = 1.0e30
      else
        gapr = abs(w_ref(i+1) - w_ref(i))
      end if
      mingap = min(gapl, gapr)

      vec = a(:, i)
      denom = real(dot_product(vec, vec))
      if (denom <= tiny_denom) then
        skipped_primary = skipped_primary + 1
        skipped_fd = skipped_fd + 1
        cycle
      end if
      if (mingap <= cluster_tol * (1.0e0 + abs(w_ref(i)))) then
        skipped_primary = skipped_primary + 1
        skipped_fd = skipped_fd + 1
        cycle
      end if

      y = matmul(ad_orig(idir, :, :), vec)
      q = dot_product(vec, y)
      dlam_formula = real(q) / denom

      rel_err = abs(dlam_formula - wd(idir, i)) / max(1.0e0, abs(dlam_formula), abs(wd(idir, i)))
      validated_primary = validated_primary + 1
      max_err_primary = max(max_err_primary, rel_err)
      if (rel_err > tol_primary) failed_primary = failed_primary + 1

      a = a0 + h * ad_orig(idir, :, :)
      call cheev(jobz, uplo, n, a, lda, w_plus, work_fd, lwork, rwork_fd, info)
      if (info /= 0) then
        write(*,*) 'FAIL: CHEEV +h info =', info
        stop 1
      end if
      a = a0 - h * ad_orig(idir, :, :)
      call cheev(jobz, uplo, n, a, lda, w_minus, work_fd, lwork, rwork_fd, info)
      if (info /= 0) then
        write(*,*) 'FAIL: CHEEV -h info =', info
        stop 1
      end if

      dlam_fd = (w_plus(i) - w_minus(i)) / (2.0e0 * h)
      rel_err = abs(dlam_fd - wd(idir, i)) / max(1.0e0, abs(dlam_fd), abs(wd(idir, i)))
      validated_fd = validated_fd + 1
      max_err_fd = max(max_err_fd, rel_err)
      if (rel_err > tol_fd) failed_fd = failed_fd + 1
      end do
    end do

    write(*,*) 'CHEEV_DV derivative validation:'
    write(*,*) '  primary validated =', validated_primary, ' skipped =', skipped_primary, &
               ' max_rel_err =', max_err_primary
    write(*,*) '  finite-diff validated =', validated_fd, ' skipped =', skipped_fd, &
               ' max_rel_err =', max_err_fd

    if (validated_primary + validated_fd == 0) then
      write(*,*) 'SKIP: No eigenvalues could be validated'
    else if (failed_primary > 0 .or. failed_fd > 0) then
      write(*,*) 'FAIL: Derivative errors exceeded thresholds'
      stop 1
    else
      write(*,*) 'PASS: CHEEV_DV derivative checks passed'
    end if
  end do

  deallocate(work, workd, work_fd)
end program test_cheev_dv
