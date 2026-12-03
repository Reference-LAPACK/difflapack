program test_zheevx_dv
  implicit none
  external :: zheevx, zheevx_dv
  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
    end subroutine
  end interface
  integer, parameter :: n = 6, lda = n, ldz = n, ndir = 2
  double precision, parameter :: h = 1.0d-5, tiny_denom = 1.0d-12
  double precision, parameter :: cluster_tol = 5.0d-4, tol_primary = 1.0d-2, tol_fd = 5.0d-1
  character :: jobz, range, uplo
  character :: jobz_values(2), range_values(3), uplo_values(2)
  integer :: info, m, lwork, ifail(n), idir, i, j, mfd
  integer :: jobz_idx, range_idx, uplo_idx
  double precision :: vl, vu, abstol
  integer :: il, iu
  complex*16 :: a0(lda, n), a(lda, n), ad(ndir, lda, n), ad_orig(ndir, lda, n)
  double precision :: w_ref(n), w(n), wd(ndir, n), w_plus(n), w_minus(n)
  complex*16 :: z_ref(ldz, n), z(ldz, n), zd(ndir, ldz, n), vec(n), y(n), q
  integer :: map_plus(n), map_minus(n), ifail_fd(n)
  complex*16, allocatable :: work(:), workd(:,:)
  double precision, allocatable :: rwork(:), rworkd(:,:)
  integer, allocatable :: iwork(:)
  integer :: iseed(4)
  integer :: validated_primary, skipped_primary, failed_primary
  integer :: validated_fd, skipped_fd, failed_fd
  double precision :: max_err_primary, max_err_fd
  double precision :: r1(1), r2(1), denom, dlam_formula, dlam_fd, rel_err
  double precision :: gapl, gapr, mingap
  jobz_values(1) = 'N'
  jobz_values(2) = 'V'
  range_values(1) = 'A'
  range_values(2) = 'I'
  range_values(3) = 'V'
  uplo_values(1) = 'L'
  uplo_values(2) = 'U'

  jobz = 'V'
  range = 'A'
  uplo = 'L'
  vl = 0.0d0
  vu = 0.0d0
  il = 0
  iu = 0
  abstol = 0.0d0
  lwork = -1
  allocate(work(1), rwork(1), iwork(1))
  call zheevx(jobz, range, uplo, n, a0, lda, vl, vu, il, iu, abstol, m, w_ref, z_ref, ldz, work, lwork, rwork, iwork, ifail, info)
  lwork = max(1, int(dble(work(1))))
  deallocate(work, rwork, iwork)
  allocate(work(lwork), workd(ndir, lwork), rwork(7*n), rworkd(ndir, 7*n), iwork(5*n))
  iseed = (/2720, 2201, 1997, 627/)
  a0 = (0.0d0, 0.0d0)
  do i = 1, n
    a0(i, i) = dcmplx(dble(i), 0.0d0)
  end do
  do j = 1, n
    do i = j + 1, n
      call dlarnv(1, iseed, 1, r1)
      call dlarnv(1, iseed, 1, r2)
      a0(i, j) = dcmplx((2.0d0*r1(1) - 1.0d0)*0.08d0, (2.0d0*r2(1) - 1.0d0)*0.08d0)
      a0(j, i) = dconjg(a0(i, j))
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

  ad_orig = ad
  do jobz_idx = 1, 2
    jobz = jobz_values(jobz_idx)
    do range_idx = 1, 3
      range = range_values(range_idx)
      if (range == 'A') then
        vl = 0.0d0
        vu = 0.0d0
        il = 0
        iu = 0
      else if (range == 'I') then
        vl = 0.0d0
        vu = 0.0d0
        il = 1
        iu = n
      else
        vl = -1.0d6
        vu = 1.0d6
        il = 0
        iu = 0
      end if

      do uplo_idx = 1, 2
        uplo = uplo_values(uplo_idx)

        write(*,*) 'Case: JOBZ=', jobz, ' RANGE=', range, ' UPLO=', uplo

        a = a0
        call zheevx(jobz, range, uplo, n, a, lda, vl, vu, il, iu, abstol, m, w_ref, z_ref, ldz, work, lwork, rwork, iwork, ifail, info)
        if (info /= 0) then
          write(*,*) 'FAIL: ZHEEVX reference info =', info
          stop 1
        end if

        a = a0
        ad = ad_orig
        call zheevx_dv(jobz, range, uplo, n, a, ad, lda, vl, vu, il, iu, abstol, m, w, wd, &
                       z, zd, ldz, work, workd, lwork, rwork, rworkd, iwork, ifail, info, ndir)
        if (jobz == 'N') then
          if (info /= -1) then
            write(*,*) 'FAIL: expected ZHEEVX_DV info=-1 for JOBZ=N, got ', info
            stop 1
          end if
          cycle
        end if
        if (info /= 0) then
          write(*,*) 'FAIL: ZHEEVX_DV info =', info
          stop 1
        end if

        validated_primary = 0
        skipped_primary = 0
        failed_primary = 0
        validated_fd = 0
        skipped_fd = 0
        failed_fd = 0
        max_err_primary = 0.0d0
        max_err_fd = 0.0d0

        do idir = 1, ndir
          do i = 1, m
      if (i == 1) then
        gapl = 1.0d30
      else
        gapl = abs(w_ref(i) - w_ref(i-1))
      end if
      if (i == m) then
        gapr = 1.0d30
      else
        gapr = abs(w_ref(i+1) - w_ref(i))
      end if
      mingap = min(gapl, gapr)

      vec = z_ref(:, i)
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
      call zheevx(jobz, range, uplo, n, a, lda, vl, vu, il, iu, abstol, mfd, w_plus, z, &
                  ldz, work, lwork, rwork, iwork, ifail_fd, info)
      if (info /= 0) then
        write(*,*) 'FAIL: ZHEEVX +h info =', info
        stop 1
      end if
      a = a0 - h * ad_orig(idir, :, :)
      call zheevx(jobz, range, uplo, n, a, lda, vl, vu, il, iu, abstol, mfd, w_minus, z, &
                  ldz, work, lwork, rwork, iwork, ifail_fd, info)
      if (info /= 0) then
        write(*,*) 'FAIL: ZHEEVX -h info =', info
        stop 1
      end if

      call match_eigs(m, w_ref, mfd, w_plus, map_plus)
      call match_eigs(m, w_ref, mfd, w_minus, map_minus)
      if (map_plus(i) == 0 .or. map_minus(i) == 0) then
        skipped_fd = skipped_fd + 1
      else
        dlam_fd = (w_plus(map_plus(i)) - w_minus(map_minus(i))) / (2.0d0*h)
        rel_err = abs(dlam_fd - wd(idir, i)) / max(1.0d0, abs(dlam_fd), abs(wd(idir, i)))
        validated_fd = validated_fd + 1
        max_err_fd = max(max_err_fd, rel_err)
        if (rel_err > tol_fd) failed_fd = failed_fd + 1
      end if
          end do
        end do

        write(*,*) 'ZHEEVX_DV derivative validation:'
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
          write(*,*) 'PASS: ZHEEVX_DV derivative checks passed'
        end if
      end do
    end do
  end do

  deallocate(work, workd, rwork, rworkd, iwork)

contains
  subroutine match_eigs(mref, wref, mtgt, wtgt, map)
    implicit none
    integer, intent(in) :: mref, mtgt
    double precision, intent(in) :: wref(mref), wtgt(n)
    integer, intent(out) :: map(mref)
    logical :: used(n)
    integer :: ii, jj, bestj
    double precision :: bestd, d, allow
    used = .false.
    do ii = 1, mref
      bestd = 1.0d30
      bestj = 0
      do jj = 1, mtgt
        if (.not. used(jj)) then
          d = abs(wtgt(jj) - wref(ii))
          if (d < bestd) then
            bestd = d
            bestj = jj
          end if
        end if
      end do
      allow = 5.0d-3 * (1.0d0 + abs(wref(ii)))
      if (bestj == 0 .or. bestd > allow) then
        map(ii) = 0
      else
        map(ii) = bestj
        used(bestj) = .true.
      end if
    end do
  end subroutine match_eigs
end program test_zheevx_dv
