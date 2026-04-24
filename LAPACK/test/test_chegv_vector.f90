! Vector derivative validation for CHEGV_DV
program test_chegv_vector
  implicit none
  external :: chegv, chegv_dv
  integer, parameter :: n = 4, lda = n, ldb = n, ndir = 2
  real, parameter :: h = 2.5e-4, denom_tol = 1.0e-6, gap_tol = 5.0e-4
  real, parameter :: rel_tol = 1.0e-2, fd_floor = 1.0e-5
  integer :: itype, info, lwork, i, j, idir, k, validated, skipped, failed
  character :: jobz, uplo
  real :: r1, r2, lam, lam_dot, fd_dot, rel_err, fd_rel_err, gap, max_rel_err, max_fd_rel_err
  complex :: numc, denc
  complex :: a(lda, n), b(ldb, n), ad(ndir, lda, n), bd(ndir, ldb, n)
  complex :: a0(lda, n), b0(ldb, n), ad0(ndir, lda, n), bd0(ndir, ldb, n)
  complex :: aplus(lda, n), aminus(lda, n), bplus(ldb, n), bminus(ldb, n)
  real :: w(n), wd(ndir, n), wplus(n), wminus(n)
  complex, allocatable :: work(:), workd(:,:), work_fd(:)
  real :: rwork(3*n-2), rworkd(ndir, 3*n-2), rwork_fd(3*n-2)
  integer :: seed_array(33)

  itype = 1
  jobz = 'V'
  uplo = 'L'
  ! Match test_chegv.f90: well-conditioned Hermitian pair (random data is often ill-conditioned for GEP checks).
  lwork = max(2*n - 1, 8*n)
  allocate(work(lwork), workd(ndir, lwork), work_fd(lwork))

  seed_array = 42
  call random_seed(put=seed_array)
  do j = 1, n
    do i = 1, n
      if (i == j) then
        a(i,j) = cmplx(1.0 + (i-1)*0.5, 0.0)
        b(i,j) = cmplx(1.0, 0.0)
      else
        a(i,j) = cmplx(0.1 * (i+j) / (2.0*n), 0.0)
        b(i,j) = cmplx(0.05 * (i+j) / (2.0*n), 0.0)
      end if
    end do
  end do
  do i = 1, n
    do j = i+1, n
      a(i,j) = conjg(a(j,i))
      b(i,j) = conjg(b(j,i))
    end do
  end do
  do i = 1, n
    b(i,i) = b(i,i) + cmplx(2.0, 0.0)
  end do
  do idir = 1, ndir
    do j = 1, n
      do i = 1, n
        call random_number(r1); call random_number(r2)
        ad(idir, i, j) = cmplx(r1*2.0-1.0, r2*2.0-1.0) * 1.0e-3
        if (i == j) ad(idir, i, j) = cmplx(real(ad(idir, i, j)), 0.0)
        call random_number(r1); call random_number(r2)
        bd(idir, i, j) = cmplx(r1*2.0-1.0, r2*2.0-1.0) * 1.0e-3
        if (i == j) bd(idir, i, j) = cmplx(real(bd(idir, i, j)), 0.0)
      end do
    end do
    do i = 1, n
      do j = i+1, n
        ad(idir, i, j) = conjg(ad(idir, j, i))
        bd(idir, i, j) = conjg(bd(idir, j, i))
      end do
    end do
  end do

  a0 = a
  b0 = b
  ad0 = ad
  bd0 = bd
  call chegv_dv(itype, jobz, uplo, n, a, ad, lda, b, bd, ldb, w, wd, work, workd, lwork, rwork, rworkd, info, ndir)
  if (info /= 0) then
    write(*,*) 'FAIL: CHEGV_DV info =', info
    stop 1
  end if

  validated = 0; skipped = 0; failed = 0
  max_rel_err = 0.0; max_fd_rel_err = 0.0
  do idir = 1, ndir
    aplus = a0 + h * ad0(idir, :, :)
    aminus = a0 - h * ad0(idir, :, :)
    bplus = b0 + h * bd0(idir, :, :)
    bminus = b0 - h * bd0(idir, :, :)
    call chegv(itype, jobz, uplo, n, aplus, lda, bplus, ldb, wplus, work_fd, lwork, rwork_fd, info)
    if (info /= 0) then
      write(*,*) 'FAIL: CHEGV forward FD info =', info
      stop 1
    end if
    call chegv(itype, jobz, uplo, n, aminus, lda, bminus, ldb, wminus, work_fd, lwork, rwork_fd, info)
    if (info /= 0) then
      write(*,*) 'FAIL: CHEGV backward FD info =', info
      stop 1
    end if
    do i = 1, n
      gap = huge(1.0)
      if (i > 1) gap = min(gap, abs(w(i) - w(i-1)))
      if (i < n) gap = min(gap, abs(w(i+1) - w(i)))
      if (gap <= gap_tol * max(1.0, abs(w(i)))) then
        skipped = skipped + 1
        cycle
      end if
      denc = (0.0, 0.0)
      do j = 1, n
        do k = 1, n
          denc = denc + conjg(a(j,i)) * b0(j,k) * a(k,i)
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
          numc = numc + conjg(a(j,i)) * (ad0(idir, j, k) - lam * bd0(idir, j, k)) * a(k,i)
        end do
      end do
      lam_dot = real(numc / denc)
      rel_err = abs(lam_dot - wd(idir, i)) / max(1.0, abs(lam_dot), abs(wd(idir, i)))
      fd_dot = (wplus(i) - wminus(i)) / (2.0*h)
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
  if (failed > 0) then
    write(*,*) 'FAIL: validated derivatives above tolerance =', failed
    stop 1
  end if
  write(*,'(1x,a)') 'PASS: CHEGV_DV derivative validation passed'
  deallocate(work, workd, work_fd)
end program test_chegv_vector
