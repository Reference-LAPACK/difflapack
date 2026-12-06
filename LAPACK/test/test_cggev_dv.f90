! Test program for CGGEV_DV: vector forward-mode derivatives of complex generalized eigenvalues (SP).

program test_cggev_dv
  implicit none

  integer, parameter :: n = 6, lda = n, ldb = n, ldvl = n, ldvr = n
  integer, parameter :: ndir = 2
  real, parameter :: h = 5.0e-4
  real, parameter :: tol_ev = 5.0e-2

  interface
    subroutine clarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      complex, intent(out) :: x(*)
    end subroutine
  end interface

  integer :: info, lwork, i, j, idir, iseed(4)
  complex :: a(lda, n), b(ldb, n)
  complex :: ad(ndir, lda, n), bd(ndir, ldb, n)
  complex :: a_save(lda, n), b_save(ldb, n)
  complex :: alpha(n), alphad(ndir, n), beta(n), betad(ndir, n)
  complex :: alpha_p(n), beta_p(n), alpha_m(n), beta_m(n)
  complex :: vl(ldvl, n), vld(ndir, ldvl, n), vr(ldvr, n), vrd(ndir, ldvr, n)
  complex :: vl_fd(ldvl, n), vr_fd(ldvr, n)
  complex, allocatable :: work(:)
  real :: rwork(8*n), rworkd(ndir*8*n)

  complex :: lam(n), lam_p(n), lam_m(n)
  complex :: cval(1), fd_val
  real :: rel_err, ref_val, max_err, dir_err
  logical :: pass

  pass = .true.
  allocate(work(1))

  iseed = (/2024, 1357, 2468, 913/)

  a = (0.0, 0.0); b = (0.0, 0.0)
  ad = (0.0, 0.0); bd = (0.0, 0.0)

  do j = 1, n
    do i = 1, n
      call clarnv(2, iseed, 1, cval)
      a(i, j) = cval(1) * (0.3, 0.0)
    end do
  end do
  do i = 1, n
    a(i, i) = a(i, i) + cmplx(real(i) * 2.0, real(i) * 0.5)
  end do

  do i = 1, n
    b(i, i) = (3.0, 0.0)
  end do
  do j = 1, n
    do i = j+1, n
      call clarnv(2, iseed, 1, cval)
      b(i, j) = cval(1) * (0.1, 0.0)
      b(j, i) = conjg(b(i, j))
    end do
  end do

  do idir = 1, ndir
    do j = 1, n
      do i = 1, n
        call clarnv(2, iseed, 1, cval)
        ad(idir, i, j) = cval(1) * (0.2, 0.0)
        call clarnv(2, iseed, 1, cval)
        bd(idir, i, j) = cval(1) * (0.1, 0.0)
      end do
    end do
  end do

  a_save = a; b_save = b

  call cggev('V', 'V', n, a, lda, b, ldb, alpha, beta, &
             vl, ldvl, vr, ldvr, work, -1, rwork, info)
  lwork = max(int(real(work(1))), 2*n)
  deallocate(work); allocate(work(lwork))

  a = a_save; b = b_save
  call cggev_dv('V', 'V', n, a, ad, lda, b, bd, ldb, &
                alpha, alphad, beta, betad, &
                vl, vld, ldvl, vr, vrd, ldvr, &
                work, lwork, rwork, rworkd, info, ndir)
  if (info /= 0) then
    print *, 'FAIL: CGGEV_DV info =', info
    stop 1
  end if

  do i = 1, n
    if (abs(beta(i)) > 1.0e-7) then
      lam(i) = alpha(i) / beta(i)
    else
      lam(i) = (0.0, 0.0)
    end if
  end do

  max_err = 0.0

  do idir = 1, ndir
    do j = 1, n
      do i = 1, n
        a(i, j) = a_save(i, j) + cmplx(h, 0.0) * ad(idir, i, j)
        b(i, j) = b_save(i, j) + cmplx(h, 0.0) * bd(idir, i, j)
      end do
    end do
    call cggev('V', 'V', n, a, lda, b, ldb, alpha_p, beta_p, &
               vl_fd, ldvl, vr_fd, ldvr, work, lwork, rwork, info)
    do i = 1, n
      if (abs(beta_p(i)) > 1.0e-7) then
        lam_p(i) = alpha_p(i) / beta_p(i)
      else
        lam_p(i) = (0.0, 0.0)
      end if
    end do

    do j = 1, n
      do i = 1, n
        a(i, j) = a_save(i, j) - cmplx(h, 0.0) * ad(idir, i, j)
        b(i, j) = b_save(i, j) - cmplx(h, 0.0) * bd(idir, i, j)
      end do
    end do
    call cggev('V', 'V', n, a, lda, b, ldb, alpha_m, beta_m, &
               vl_fd, ldvl, vr_fd, ldvr, work, lwork, rwork, info)
    do i = 1, n
      if (abs(beta_m(i)) > 1.0e-7) then
        lam_m(i) = alpha_m(i) / beta_m(i)
      else
        lam_m(i) = (0.0, 0.0)
      end if
    end do

    call match_eigenvalues_c(n, lam, lam_p)
    call match_eigenvalues_c(n, lam, lam_m)

    dir_err = 0.0
    do i = 1, n
      fd_val = (lam_p(i) - lam_m(i)) / cmplx(2.0 * h, 0.0)
      ref_val = max(abs(alphad(idir, i)), abs(fd_val), 1.0e-6)
      rel_err = abs(alphad(idir, i) - fd_val) / ref_val
      dir_err = max(dir_err, rel_err)
    end do

    print *, '  dir', idir, ' max rel error:', dir_err
    max_err = max(max_err, dir_err)
  end do

  print *, 'Max rel error (all dirs):', max_err
  if (max_err > tol_ev) then
    print *, 'FAIL: eigenvalue derivative error too large'
    pass = .false.
  end if

  deallocate(work)
  if (pass) then
    print *, 'PASS.'
  else
    print *, 'FAIL: See errors above.'
    stop 1
  end if

contains

  subroutine match_eigenvalues_c(nn, ref, fd)
    integer, intent(in) :: nn
    complex, intent(in) :: ref(nn)
    complex, intent(inout) :: fd(nn)
    integer :: ii, jj, best_j
    real :: dist, best_dist
    complex :: tmp(nn)
    logical :: used(nn)

    used = .false.
    tmp = fd

    do ii = 1, nn
      best_dist = 1.0e30
      best_j = ii
      do jj = 1, nn
        if (used(jj)) cycle
        dist = abs(ref(ii) - tmp(jj))**2
        if (dist < best_dist) then
          best_dist = dist
          best_j = jj
        end if
      end do
      fd(ii) = tmp(best_j)
      used(best_j) = .true.
    end do
  end subroutine

end program test_cggev_dv
