! Test program for CGGEV_BV: vector reverse-mode derivatives of complex generalized eigenvalues (SP).

program test_cggev_bv
  implicit none

  integer, parameter :: n = 6, lda = n, ldb = n, ldvl = n, ldvr = n
  integer, parameter :: ndir = 2
  real, parameter :: h = 5.0e-4
  real, parameter :: tol = 5.0e-2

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
  complex :: adir(lda, n), bdir(ldb, n)
  complex :: alpha(n), alphad(ndir, n), beta(n), betad(ndir, n)
  complex :: alpha_p(n), beta_p(n), alpha_m(n), beta_m(n)
  complex :: vl(ldvl, n), vld(ndir, ldvl, n), vr(ldvr, n), vrd(ndir, ldvr, n)
  complex :: vl_fd(ldvl, n), vr_fd(ldvr, n)
  complex, allocatable :: work(:), workd(:)
  real :: rwork(8*n), rworkd(8*n)

  complex :: lam(n), lam_p(n), lam_m(n)
  complex :: cval(1), lp, lm
  real :: vjp_ad, vjp_fd, abs_err, abs_ref, rel_err, max_err
  logical :: pass

  pass = .true.

  iseed = (/2024, 1357, 2468, 913/)

  a = (0.0, 0.0); b = (0.0, 0.0)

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

  do j = 1, n
    do i = 1, n
      call clarnv(2, iseed, 1, cval)
      adir(i, j) = cval(1) * (0.2, 0.0)
      call clarnv(2, iseed, 1, cval)
      bdir(i, j) = cval(1) * (0.1, 0.0)
    end do
  end do

  do idir = 1, ndir
    do i = 1, n
      call clarnv(2, iseed, 1, cval)
      alphad(idir, i) = cval(1) * (0.5, 0.0)
      betad(idir, i) = (0.0, 0.0)
    end do
  end do

  a_save = a; b_save = b

  allocate(work(1), workd(1))
  call cggev('V', 'V', n, a, lda, b, ldb, alpha, beta, &
             vl, ldvl, vr, ldvr, work, -1, rwork, info)
  lwork = max(int(real(work(1))), 2*n)
  deallocate(work, workd)
  allocate(work(lwork), workd(lwork))

  vld = (0.0, 0.0); vrd = (0.0, 0.0)

  a = a_save; b = b_save
  call cggev_bv('N', 'N', n, a, ad, lda, b, bd, ldb, &
                alpha, alphad, beta, betad, &
                vl, vld, ldvl, vr, vrd, ldvr, &
                work, workd, lwork, rwork, rworkd, info, ndir)
  if (info /= 0) then
    print *, 'FAIL: CGGEV_BV info =', info
    stop 1
  end if

  ! Compute primal eigenvalues
  a = a_save; b = b_save
  call cggev('V', 'V', n, a, lda, b, ldb, alpha, beta, &
             vl, ldvl, vr, ldvr, work, lwork, rwork, info)
  do i = 1, n
    if (abs(beta(i)) > 1.0e-7) then
      lam(i) = alpha(i) / beta(i)
    else
      lam(i) = (0.0, 0.0)
    end if
  end do

  ! FD forward
  do j = 1, n
    do i = 1, n
      a(i, j) = a_save(i, j) + cmplx(h, 0.0) * adir(i, j)
      b(i, j) = b_save(i, j) + cmplx(h, 0.0) * bdir(i, j)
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

  ! FD backward
  do j = 1, n
    do i = 1, n
      a(i, j) = a_save(i, j) - cmplx(h, 0.0) * adir(i, j)
      b(i, j) = b_save(i, j) - cmplx(h, 0.0) * bdir(i, j)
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

  max_err = 0.0

  do idir = 1, ndir
    vjp_ad = 0.0
    do j = 1, n
      do i = 1, n
        vjp_ad = vjp_ad + real(conjg(ad(idir, i, j)) * adir(i, j)) &
                        + real(conjg(bd(idir, i, j)) * bdir(i, j))
      end do
    end do

    lp = (0.0, 0.0); lm = (0.0, 0.0)
    do i = 1, n
      lp = lp + conjg(alphad(idir, i)) * lam_p(i)
      lm = lm + conjg(alphad(idir, i)) * lam_m(i)
    end do
    vjp_fd = real(lp - lm) / (2.0 * h)

    abs_err = abs(vjp_fd - vjp_ad)
    abs_ref = max(abs(vjp_ad), abs(vjp_fd), 1.0e-6)
    rel_err = abs_err / abs_ref

    print *, '  dir', idir, ': VJP analytical =', vjp_ad, '  VJP FD =', vjp_fd, '  rel_err =', rel_err
    max_err = max(max_err, rel_err)
  end do

  print *, 'Max rel error (all dirs):', max_err
  if (max_err > tol) then
    print *, 'FAIL: VJP mismatch'
    pass = .false.
  end if

  deallocate(work, workd)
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

end program test_cggev_bv
